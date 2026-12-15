//! Input sources: format / compression sniffing and batched record reading.
//!
//! * Plain FASTQ files are memory-mapped and parsed **zero-copy**: batches
//!   share the mapping and carry only record offsets.
//! * Everything else (gzip / BGZF, bzip2, xz, zstd, FASTA, stdin) is streamed
//!   through a decoder into owned buffers that are cut at record boundaries.
//!
//! Compression and format are detected from the content (magic bytes and the
//! first record character), never from the file extension.

use std::fs::File;
use std::io::{self, BufReader, Cursor, Read};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;

use memchr::{memchr, memrchr};
use memmap2::Mmap;

use crate::core::fastq::{parse_fasta_into, phred64_to_33, FastqParser, ParseError, RecordSpan};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Compression {
    None,
    Gzip,
    Bzip2,
    Xz,
    Zstd,
}

impl Compression {
    pub fn sniff(magic: &[u8]) -> Self {
        match magic {
            [0x1f, 0x8b, ..] => Compression::Gzip,
            [b'B', b'Z', b'h', ..] => Compression::Bzip2,
            [0xfd, b'7', b'z', b'X', b'Z', 0x00, ..] => Compression::Xz,
            [0x28, 0xb5, 0x2f, 0xfd, ..] => Compression::Zstd,
            _ => Compression::None,
        }
    }
    pub fn label(&self) -> &'static str {
        match self {
            Compression::None => "",
            Compression::Gzip => "gzip",
            Compression::Bzip2 => "bzip2",
            Compression::Xz => "xz",
            Compression::Zstd => "zstd",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Fastq,
    Fasta,
}

/// Owned or memory-mapped batch storage.
pub enum BatchData {
    Mapped(Arc<Mmap>),
    Owned(Vec<u8>),
}

impl BatchData {
    #[inline]
    pub fn bytes(&self) -> &[u8] {
        match self {
            BatchData::Mapped(m) => m,
            BatchData::Owned(v) => v,
        }
    }
}

/// A batch of records. `spans` index into `data`.
pub struct Batch {
    pub data: BatchData,
    pub spans: Vec<RecordSpan>,
    pub malformed: u64,
    /// First parse errors of this batch (for logging).
    pub errors: Vec<ParseError>,
    /// Input bytes consumed so far (compressed bytes for compressed input).
    pub progress_bytes: u64,
}

impl Batch {
    pub fn len(&self) -> usize {
        self.spans.len()
    }
    pub fn is_empty(&self) -> bool {
        self.spans.is_empty()
    }
}

/// Counts bytes read from the underlying (possibly compressed) input.
struct CountingReader<R> {
    inner: R,
    count: Arc<AtomicU64>,
}

impl<R: Read> Read for CountingReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.count.fetch_add(n as u64, Ordering::Relaxed);
        Ok(n)
    }
}

/// Runs a decoder on its own thread, so decompression overlaps record
/// parsing. Blocks travel through a small bounded queue and their buffers are
/// recycled. The thread ends at end of input, on an error, or when the
/// reader is dropped.
struct ThreadedReader {
    rx: crossbeam_channel::Receiver<io::Result<Vec<u8>>>,
    free: crossbeam_channel::Sender<Vec<u8>>,
    cur: Vec<u8>,
    pos: usize,
    done: bool,
}

const DECODE_BLOCK: usize = 4 << 20;

impl ThreadedReader {
    fn spawn(mut inner: Box<dyn Read + Send>) -> io::Result<Self> {
        let (tx, rx) = crossbeam_channel::bounded::<io::Result<Vec<u8>>>(4);
        let (free, free_rx) = crossbeam_channel::bounded::<Vec<u8>>(6);
        std::thread::Builder::new().name("decompress".into()).spawn(move || loop {
            // Recycled blocks keep their (initialised) length, so this zeroes at most once.
            let mut block = free_rx.try_recv().unwrap_or_default();
            block.resize(DECODE_BLOCK, 0);
            let mut n = 0;
            let result = loop {
                match inner.read(&mut block[n..]) {
                    Ok(0) => break Ok(()),
                    Ok(k) => {
                        n += k;
                        if n == block.len() {
                            break Ok(());
                        }
                    }
                    Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                    Err(e) => break Err(e),
                }
            };
            block.truncate(n);
            let last = n == 0 || result.is_err();
            if n > 0 && tx.send(Ok(block)).is_err() {
                return;
            }
            if let Err(e) = result {
                let _ = tx.send(Err(e));
            }
            if last {
                return;
            }
        })?;
        Ok(Self { rx, free, cur: Vec::new(), pos: 0, done: false })
    }
}

impl Read for ThreadedReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        while self.pos == self.cur.len() {
            if self.done {
                return Ok(0);
            }
            match self.rx.recv() {
                Ok(Ok(block)) => {
                    let old = std::mem::replace(&mut self.cur, block);
                    let _ = self.free.try_send(old);
                    self.pos = 0;
                }
                Ok(Err(e)) => {
                    self.done = true;
                    return Err(e);
                }
                Err(_) => self.done = true,
            }
        }
        let n = buf.len().min(self.cur.len() - self.pos);
        buf[..n].copy_from_slice(&self.cur[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

enum Kind {
    Mapped { mmap: Arc<Mmap>, parser: FastqParser },
    Stream { reader: Box<dyn Read + Send>, counter: Arc<AtomicU64>, pending: Vec<u8>, eof: bool },
}

/// Batch-size limits.
#[derive(Clone, Copy, Debug)]
pub struct BatchLimits {
    pub max_records: usize,
    pub max_bytes: usize,
}

impl Default for BatchLimits {
    fn default() -> Self {
        Self { max_records: 1 << 16, max_bytes: 24 << 20 }
    }
}

/// An open input file (or stdin).
pub struct Source {
    pub path: String,
    pub file_size: u64,
    pub compression: Compression,
    pub format: Format,
    kind: Kind,
    strict: bool,
    /// Emit placeholder spans for malformed records (paired-end alignment).
    keep_markers: bool,
    phred64: bool,
    remaining: Option<u64>,
    done: bool,
}

const MAX_ERRORS_KEPT: usize = 5;

fn invalid(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

impl Source {
    /// Open `path` (`-` = stdin).
    pub fn open(path: &str, strict: bool, keep_markers: bool, max_records: Option<u64>) -> io::Result<Self> {
        let counter = Arc::new(AtomicU64::new(0));
        let (file_size, mut raw): (u64, Box<dyn Read + Send>) = if path == "-" {
            (0, Box::new(io::stdin()))
        } else {
            let f = File::open(path).map_err(|e| io::Error::new(e.kind(), format!("{path}: {e}")))?;
            let size = f.metadata()?.len();
            (size, Box::new(f))
        };

        // Magic bytes.
        let mut magic = Vec::with_capacity(6);
        (&mut raw).take(6).read_to_end(&mut magic)?;
        let compression = Compression::sniff(&magic);

        // Plain file: decide format from the first record character and mmap FASTQ.
        if compression == Compression::None && path != "-" && file_size > 0 {
            let file = File::open(path)?;
            // SAFETY: the file is opened read-only; concurrent truncation by
            // another process is outside our control (as for every mmap reader).
            let mmap = unsafe { Mmap::map(&file)? };
            #[cfg(unix)]
            let _ = mmap.advise(memmap2::Advice::Sequential);
            let format = sniff_format(&mmap).ok_or_else(|| {
                invalid(format!("{path}: not a FASTQ/FASTA file (first record must start with '@' or '>')"))
            })?;
            if format == Format::Fastq {
                return Ok(Self {
                    path: path.to_string(),
                    file_size,
                    compression,
                    format,
                    kind: Kind::Mapped { mmap: Arc::new(mmap), parser: FastqParser::new() },
                    strict,
                    keep_markers,
                    phred64: false,
                    remaining: max_records,
                    done: false,
                });
            }
        }

        let counted = CountingReader { inner: Cursor::new(magic).chain(raw), count: counter.clone() };
        let buffered = BufReader::with_capacity(1 << 20, counted);
        let decoder: Box<dyn Read + Send> = match compression {
            Compression::None => Box::new(buffered),
            Compression::Gzip => Box::new(flate2::bufread::MultiGzDecoder::new(buffered)),
            Compression::Bzip2 => Box::new(bzip2::bufread::MultiBzDecoder::new(buffered)),
            Compression::Xz => Box::new(liblzma::bufread::XzDecoder::new_multi_decoder(buffered)),
            Compression::Zstd => Box::new(zstd::stream::read::Decoder::with_buffer(buffered)?),
        };
        // Decompress (or read stdin) on a separate thread while this one parses.
        let reader: Box<dyn Read + Send> = Box::new(ThreadedReader::spawn(decoder)?);
        let mut src = Self {
            path: path.to_string(),
            file_size,
            compression,
            format: Format::Fastq,
            kind: Kind::Stream { reader, counter, pending: Vec::new(), eof: false },
            strict,
            keep_markers,
            phred64: false,
            remaining: max_records,
            done: false,
        };
        // Peek decompressed content to decide the format.
        if let Kind::Stream { reader, pending, eof, .. } = &mut src.kind {
            let mut chunk = vec![0u8; 64 << 10];
            while pending.len() < 4096 && !*eof {
                let n = reader.read(&mut chunk).map_err(|e| io::Error::new(e.kind(), format!("{path}: {e}")))?;
                if n == 0 {
                    *eof = true;
                }
                pending.extend_from_slice(&chunk[..n]);
            }
            src.format = match sniff_format(pending) {
                Some(f) => f,
                None if pending.iter().all(|b| b.is_ascii_whitespace()) => Format::Fastq, // empty input
                None => {
                    return Err(invalid(format!(
                        "{path}: not a FASTQ/FASTA file (first record must start with '@' or '>')"
                    )))
                }
            };
        }
        Ok(src)
    }

    pub fn format_label(&self) -> String {
        let f = match self.format {
            Format::Fastq => "FASTQ",
            Format::Fasta => "FASTA",
        };
        match self.compression {
            Compression::None => f.to_string(),
            c => format!("{f} ({})", c.label()),
        }
    }

    pub fn set_phred64(&mut self, on: bool) {
        self.phred64 = on;
    }

    /// Bytes of input consumed so far.
    pub fn progress_bytes(&self) -> u64 {
        match &self.kind {
            Kind::Mapped { parser, .. } => parser.pos as u64,
            Kind::Stream { counter, .. } => counter.load(Ordering::Relaxed),
        }
    }

    /// Read the next batch, or `None` at end of input.
    pub fn next_batch(&mut self, limits: BatchLimits) -> io::Result<Option<Batch>> {
        if self.done {
            return Ok(None);
        }
        let max_records = match self.remaining {
            Some(0) => {
                self.done = true;
                return Ok(None);
            }
            Some(r) => (r.min(limits.max_records as u64)) as usize,
            None => limits.max_records,
        };
        let mut batch = match self.format {
            Format::Fastq => self.next_fastq(max_records, limits.max_bytes)?,
            Format::Fasta => self.next_fasta(max_records, limits.max_bytes)?,
        };
        if batch.spans.is_empty() {
            self.done = true;
            return Ok(None);
        }
        if let Some(r) = self.remaining.as_mut() {
            *r = r.saturating_sub(batch.spans.len() as u64);
        }
        if self.phred64 {
            batch.data = convert_phred64(batch.data, &mut batch.spans);
        }
        batch.progress_bytes = self.progress_bytes();
        Ok(Some(batch))
    }

    fn next_fastq(&mut self, max_records: usize, max_bytes: usize) -> io::Result<Batch> {
        let mut spans = Vec::with_capacity(max_records.min(1 << 16));
        let mut malformed = 0;
        let mut errors = Vec::new();
        let strict = self.strict;
        let keep = self.keep_markers;
        let path = self.path.clone();
        let mut handle_err = |e: ParseError, spans: &mut Vec<RecordSpan>| -> io::Result<()> {
            if strict {
                return Err(invalid(format!("{path}: {e}")));
            }
            malformed += 1;
            if errors.len() < MAX_ERRORS_KEPT {
                errors.push(e);
            }
            if keep {
                spans.push(RecordSpan::malformed());
            }
            Ok(())
        };
        match &mut self.kind {
            Kind::Mapped { mmap, parser } => {
                let buf: &[u8] = mmap;
                let start = parser.pos;
                while spans.len() < max_records && parser.pos - start < max_bytes {
                    match parser.next(buf) {
                        Ok(Some(s)) => spans.push(s),
                        Ok(None) => break,
                        Err(e) => handle_err(e, &mut spans)?,
                    }
                }
                Ok(Batch { data: BatchData::Mapped(mmap.clone()), spans, malformed, errors, progress_bytes: 0 })
            }
            Kind::Stream { reader, pending, eof, .. } => {
                let mut buf = std::mem::take(pending);
                let mut target = max_bytes.max(1 << 16);
                let mut parser = FastqParser::new();
                loop {
                    fill(reader.as_mut(), &mut buf, target, eof)?;
                    while spans.len() < max_records {
                        if !*eof && !has_complete_fastq_record(&buf, parser.pos) {
                            break;
                        }
                        match parser.next(&buf) {
                            Ok(Some(s)) => spans.push(s),
                            Ok(None) => break,
                            Err(e) => {
                                let offset = e.offset;
                                handle_err(e, &mut spans)?;
                                if !*eof && parser.pos >= buf.len() {
                                    // Resync ran off the buffer: restart at the last line start.
                                    parser.pos =
                                        memrchr(b'\n', &buf[offset..]).map(|i| offset + i + 1).unwrap_or(buf.len());
                                    break;
                                }
                            }
                        }
                    }
                    let progressed = !spans.is_empty() || parser.pos > 0;
                    if progressed || *eof {
                        break;
                    }
                    // A single record larger than the buffer: read more.
                    target = buf.len() * 2;
                }
                *pending = buf[parser.pos..].to_vec();
                buf.truncate(parser.pos);
                Ok(Batch { data: BatchData::Owned(buf), spans, malformed, errors, progress_bytes: 0 })
            }
        }
    }

    fn next_fasta(&mut self, max_records: usize, max_bytes: usize) -> io::Result<Batch> {
        let Kind::Stream { reader, pending, eof, .. } = &mut self.kind else {
            unreachable!("FASTA is always streamed")
        };
        let mut buf = std::mem::take(pending);
        let mut target = max_bytes.max(1 << 16);
        let boundary = loop {
            fill(reader.as_mut(), &mut buf, target, eof)?;
            if *eof {
                break buf.len();
            }
            // Cut before the last record header (it may be incomplete).
            match memrchr_record_start(&buf) {
                Some(b) if b > 0 => break b,
                _ => target = buf.len() * 2,
            }
        };
        let mut out = Vec::with_capacity(boundary);
        let mut spans = Vec::new();
        parse_fasta_into(&buf[..boundary], &mut out, &mut spans);
        *pending = buf[boundary..].to_vec();
        if spans.len() > max_records {
            spans.truncate(max_records);
            self.done = true;
        }
        Ok(Batch { data: BatchData::Owned(out), spans, malformed: 0, errors: Vec::new(), progress_bytes: 0 })
    }
}

/// Read into `buf` until it holds at least `target` bytes or the input ends.
fn fill(reader: &mut (dyn Read + Send), buf: &mut Vec<u8>, target: usize, eof: &mut bool) -> io::Result<()> {
    if *eof {
        return Ok(());
    }
    if buf.capacity() < target {
        buf.reserve(target - buf.len());
    }
    // Zero the spare capacity once, read into it, then cut to what was read.
    let mut len = buf.len();
    let cap = buf.capacity().max(len + (64 << 10));
    buf.resize(cap, 0);
    let result = loop {
        if len >= target || len == cap {
            break Ok(());
        }
        match reader.read(&mut buf[len..]) {
            Ok(0) => {
                *eof = true;
                break Ok(());
            }
            Ok(n) => len += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => break Err(e),
        }
    };
    buf.truncate(len);
    result
}

/// True if four complete lines (after blank lines) follow `pos`.
#[inline]
fn has_complete_fastq_record(buf: &[u8], mut pos: usize) -> bool {
    while pos < buf.len() && (buf[pos] == b'\n' || buf[pos] == b'\r') {
        pos += 1;
    }
    for _ in 0..4 {
        match memchr(b'\n', &buf[pos.min(buf.len())..]) {
            Some(i) => pos += i + 1,
            None => return false,
        }
    }
    true
}

/// Offset of the last line beginning with '>'.
fn memrchr_record_start(buf: &[u8]) -> Option<usize> {
    let mut end = buf.len();
    while let Some(i) = memrchr(b'\n', &buf[..end]) {
        if buf.get(i + 1) == Some(&b'>') {
            return Some(i + 1);
        }
        end = i;
    }
    None
}

/// First non-whitespace character decides the format.
pub fn sniff_format(buf: &[u8]) -> Option<Format> {
    match buf.iter().find(|b| !b.is_ascii_whitespace()) {
        Some(b'@') => Some(Format::Fastq),
        Some(b'>') => Some(Format::Fasta),
        _ => None,
    }
}

/// Copy a batch into owned storage with Phred+64 qualities converted to +33.
pub fn convert_phred64(data: BatchData, spans: &mut [RecordSpan]) -> BatchData {
    match data {
        BatchData::Owned(mut v) => {
            for s in spans.iter().filter(|s| !s.is_malformed() && s.qual_start != crate::core::fastq::NO_QUAL) {
                phred64_to_33(&mut v[s.qual_start..s.qual_start + s.seq_len as usize]);
            }
            BatchData::Owned(v)
        }
        BatchData::Mapped(m) => {
            let src: &[u8] = &m;
            let total: usize = spans.iter().map(|s| s.id_len as usize + 2 * s.seq_len as usize).sum();
            let mut out = Vec::with_capacity(total);
            for s in spans.iter_mut().filter(|s| !s.is_malformed()) {
                let r = s.get(src);
                let id_start = out.len();
                out.extend_from_slice(r.id);
                let seq_start = out.len();
                out.extend_from_slice(r.seq);
                let qual_start = out.len();
                if let Some(q) = r.qual {
                    out.extend_from_slice(q);
                    phred64_to_33(&mut out[qual_start..]);
                }
                s.id_start = id_start;
                s.seq_start = seq_start;
                s.qual_start = if r.qual.is_some() { qual_start } else { crate::core::fastq::NO_QUAL };
            }
            BatchData::Owned(out)
        }
    }
}
