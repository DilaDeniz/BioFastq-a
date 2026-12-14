//! In-memory FASTQ / FASTA parsing over a byte buffer.
//!
//! Used for memory-mapped plain FASTQ files (zero-copy) and by the browser
//! build. Records are returned as compact [`RecordSpan`] offsets into the
//! buffer. Every record is validated (`@` header, `+` separator, sequence and
//! quality lengths equal); in lenient mode a malformed record is skipped and
//! the parser re-synchronises on the next plausible record.

use memchr::memchr;

/// A borrowed record.
#[derive(Clone, Copy, Debug)]
pub struct RecordRef<'a> {
    pub id: &'a [u8],
    pub seq: &'a [u8],
    pub qual: Option<&'a [u8]>,
}

/// Offsets of one record inside a buffer. For FASTA, `qual_start == NO_QUAL`.
#[derive(Clone, Copy, Debug)]
pub struct RecordSpan {
    pub id_start: usize,
    pub seq_start: usize,
    pub qual_start: usize,
    pub id_len: u32,
    pub seq_len: u32,
}

pub const NO_QUAL: usize = usize::MAX;
/// `qual_start` of a placeholder for a skipped malformed record (keeps
/// paired-end inputs aligned record-by-record).
pub const MALFORMED: usize = usize::MAX - 1;

impl RecordSpan {
    pub const fn malformed() -> Self {
        Self { id_start: 0, seq_start: 0, qual_start: MALFORMED, id_len: 0, seq_len: 0 }
    }
    #[inline]
    pub fn is_malformed(&self) -> bool {
        self.qual_start == MALFORMED
    }
    #[inline]
    pub fn get<'a>(&self, buf: &'a [u8]) -> RecordRef<'a> {
        let seq_len = self.seq_len as usize;
        RecordRef {
            id: &buf[self.id_start..self.id_start + self.id_len as usize],
            seq: &buf[self.seq_start..self.seq_start + seq_len],
            qual: if self.qual_start == NO_QUAL {
                None
            } else {
                Some(&buf[self.qual_start..self.qual_start + seq_len])
            },
        }
    }
    /// Approximate on-disk size of the record in bytes.
    pub fn disk_len(&self) -> u64 {
        let q = if self.qual_start == NO_QUAL { 0 } else { self.seq_len as u64 + 3 };
        self.id_len as u64 + self.seq_len as u64 + q + 3
    }
}

/// A malformed record.
#[derive(Debug, Clone)]
pub struct ParseError {
    /// Byte offset of the start of the offending record.
    pub offset: usize,
    pub message: String,
}

impl std::fmt::Display for ParseError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "malformed FASTQ record at byte {}: {}", self.offset, self.message)
    }
}

/// Read one line starting at `pos`; returns (start, content_len_without_\r, next_pos).
#[inline]
fn line(buf: &[u8], pos: usize) -> Option<(usize, usize, usize)> {
    if pos >= buf.len() {
        return None;
    }
    let rest = &buf[pos..];
    let (end, next) = match memchr(b'\n', rest) {
        Some(i) => (i, pos + i + 1),
        None => (rest.len(), buf.len()),
    };
    let len = if end > 0 && rest[end - 1] == b'\r' { end - 1 } else { end };
    Some((pos, len, next))
}

/// Incremental FASTQ parser over a byte buffer.
#[derive(Debug, Clone, Default)]
pub struct FastqParser {
    pub pos: usize,
}

impl FastqParser {
    pub fn new() -> Self {
        Self { pos: 0 }
    }

    /// Parse the next record. `Ok(None)` at end of input. On `Err`, the parser
    /// has already advanced past the bad record (call again to continue).
    pub fn next(&mut self, buf: &[u8]) -> Result<Option<RecordSpan>, ParseError> {
        // Skip blank lines between records / at EOF.
        while self.pos < buf.len() && (buf[self.pos] == b'\n' || buf[self.pos] == b'\r') {
            self.pos += 1;
        }
        let start = self.pos;
        let Some((h, hlen, p1)) = line(buf, start) else { return Ok(None) };
        let fail = |this: &mut Self, msg: &str| -> Result<Option<RecordSpan>, ParseError> {
            this.pos = resync(buf, start + 1);
            Err(ParseError { offset: start, message: msg.to_string() })
        };
        if buf[h] != b'@' {
            return fail(self, "header line does not start with '@'");
        }
        let Some((s, slen, p2)) = line(buf, p1) else { return fail(self, "truncated record (missing sequence)") };
        let Some((plus, _, p3)) = line(buf, p2) else { return fail(self, "truncated record (missing '+' line)") };
        if buf[plus] != b'+' {
            return fail(self, "separator line does not start with '+'");
        }
        let Some((q, qlen, p4)) = line(buf, p3) else { return fail(self, "truncated record (missing quality)") };
        if qlen != slen {
            return fail(self, &format!("sequence length {slen} != quality length {qlen}"));
        }
        self.pos = p4;
        Ok(Some(RecordSpan {
            id_start: h + 1,
            id_len: (hlen - 1) as u32,
            seq_start: s,
            seq_len: slen as u32,
            qual_start: q,
        }))
    }
}

/// Find the next offset ≥ `from` that starts a plausible FASTQ record
/// (a line beginning with '@' whose line+2 begins with '+').
fn resync(buf: &[u8], from: usize) -> usize {
    let mut pos = from;
    // Move to the start of the next line.
    match memchr(b'\n', &buf[pos.min(buf.len())..]) {
        Some(i) => pos += i + 1,
        None => return buf.len(),
    }
    while pos < buf.len() {
        if buf[pos] == b'@' {
            if let Some((_, _, p1)) = line(buf, pos) {
                if let Some((_, _, p2)) = line(buf, p1) {
                    if p2 < buf.len() && buf[p2] == b'+' {
                        return pos;
                    }
                }
            }
        }
        match memchr(b'\n', &buf[pos..]) {
            Some(i) => pos += i + 1,
            None => return buf.len(),
        }
    }
    buf.len()
}

/// Parse (possibly multi-line) FASTA into `out`, appending one span per record.
/// Sequence lines are concatenated, so spans index into `out`, not `buf`.
pub fn parse_fasta_into(buf: &[u8], out: &mut Vec<u8>, spans: &mut Vec<RecordSpan>) {
    let mut pos = 0;
    let mut cur: Option<(usize, u32, usize)> = None; // (id_start, id_len, seq_start) in `out`
    let finish = |cur: Option<(usize, u32, usize)>, out: &Vec<u8>, spans: &mut Vec<RecordSpan>| {
        if let Some((id_start, id_len, seq_start)) = cur {
            spans.push(RecordSpan {
                id_start,
                id_len,
                seq_start,
                seq_len: (out.len() - seq_start) as u32,
                qual_start: NO_QUAL,
            });
        }
    };
    while let Some((s, len, next)) = line(buf, pos) {
        let l = &buf[s..s + len];
        if l.first() == Some(&b'>') {
            finish(cur.take(), out, spans);
            let id_start = out.len();
            out.extend_from_slice(&l[1..]);
            cur = Some((id_start, (len - 1) as u32, out.len()));
        } else if cur.is_some() {
            out.extend(l.iter().filter(|b| !b.is_ascii_whitespace()));
        }
        pos = next;
    }
    finish(cur.take(), out, spans);
}

/// Guess the Phred offset from quality strings: 64 if no character below '@'
/// (64) appears and some are above 'J' (74); otherwise 33.
pub fn detect_phred_offset<'a>(quals: impl IntoIterator<Item = &'a [u8]>) -> u8 {
    let (mut lo, mut hi, mut seen) = (u8::MAX, 0u8, false);
    for q in quals {
        for &b in q {
            lo = lo.min(b);
            hi = hi.max(b);
            seen = true;
        }
    }
    if seen && lo >= 64 && hi > 74 {
        64
    } else {
        33
    }
}

/// Convert Phred+64 qualities to Phred+33 in place.
pub fn phred64_to_33(qual: &mut [u8]) {
    for b in qual {
        *b = b.saturating_sub(31).max(33);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_and_validates() {
        let buf = b"@r1 c\nACGT\n+\nIIII\n@r2\r\nAC\r\n+r2\r\nII\r\n\n";
        let mut p = FastqParser::new();
        let a = p.next(buf).unwrap().unwrap().get(buf);
        assert_eq!((a.id, a.seq, a.qual.unwrap()), (&b"r1 c"[..], &b"ACGT"[..], &b"IIII"[..]));
        let b = p.next(buf).unwrap().unwrap().get(buf);
        assert_eq!((b.id, b.seq, b.qual.unwrap()), (&b"r2"[..], &b"AC"[..], &b"II"[..]));
        assert!(p.next(buf).unwrap().is_none());
    }

    #[test]
    fn skips_malformed_and_resyncs() {
        let buf = b"@bad\nACGT\n+\nIII\n@ok\nAC\n+\nII\n";
        let mut p = FastqParser::new();
        let err = p.next(buf).unwrap_err();
        assert!(err.message.contains("length"));
        let ok = p.next(buf).unwrap().unwrap().get(buf);
        assert_eq!(ok.id, b"ok");
        assert!(p.next(buf).unwrap().is_none());
    }

    #[test]
    fn missing_final_newline() {
        let buf = b"@r\nAC\n+\nII";
        let mut p = FastqParser::new();
        assert_eq!(p.next(buf).unwrap().unwrap().get(buf).qual.unwrap(), b"II");
    }

    #[test]
    fn fasta_multiline() {
        let mut out = Vec::new();
        let mut spans = Vec::new();
        parse_fasta_into(b">a desc\nACG\nTT\n>b\nGG\n", &mut out, &mut spans);
        assert_eq!(spans.len(), 2);
        let a = spans[0].get(&out);
        assert_eq!((a.id, a.seq), (&b"a desc"[..], &b"ACGTT"[..]));
        assert!(a.qual.is_none());
        assert_eq!(spans[1].get(&out).seq, b"GG");
    }

    #[test]
    fn phred_detection() {
        assert_eq!(detect_phred_offset([&b"IIII#"[..]]), 33);
        assert_eq!(detect_phred_offset([&b"hhhhB"[..]]), 64);
        let mut q = b"h@".to_vec();
        phred64_to_33(&mut q);
        assert_eq!(q, b"I!");
    }
}
