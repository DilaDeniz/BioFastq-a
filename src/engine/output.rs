//! Processed-read output with parallel gzip compression.
//!
//! Worker threads compress their own chunk of output into an independent gzip
//! member ([`encode`]); the driver writes the members in input order. A
//! multi-member gzip file is a valid gzip file (RFC 1952) and is read
//! transparently by `zcat`, `gzip -d`, htslib, Python's `gzip`, etc.

use std::fs::File;
use std::io::{self, BufWriter, Write};

use flate2::write::GzEncoder;
use flate2::Compression;

/// Destination for processed reads (`-` = stdout, `*.gz` = gzip).
pub struct OutputSink {
    pub path: String,
    w: Box<dyn Write + Send>,
    gzip: bool,
    level: u32,
    written: u64,
}

impl OutputSink {
    pub fn create(path: &str, level: u32) -> io::Result<Self> {
        let gzip = path.to_ascii_lowercase().ends_with(".gz");
        let w: Box<dyn Write + Send> = if path == "-" {
            Box::new(BufWriter::with_capacity(1 << 20, io::stdout()))
        } else {
            if let Some(parent) = std::path::Path::new(path).parent() {
                if !parent.as_os_str().is_empty() {
                    std::fs::create_dir_all(parent)?;
                }
            }
            let f = File::create(path).map_err(|e| io::Error::new(e.kind(), format!("{path}: {e}")))?;
            Box::new(BufWriter::with_capacity(1 << 20, f))
        };
        Ok(Self { path: path.to_string(), w, gzip, level: level.min(9), written: 0 })
    }

    pub fn gzip(&self) -> bool {
        self.gzip
    }

    pub fn level(&self) -> u32 {
        self.level
    }

    /// Write an already-encoded chunk (see [`encode`]).
    pub fn write(&mut self, data: &[u8]) -> io::Result<()> {
        self.written += data.len() as u64;
        self.w.write_all(data)
    }

    pub fn finish(mut self) -> io::Result<()> {
        if self.gzip && self.written == 0 {
            // Always produce a valid (empty) gzip file.
            let empty = GzEncoder::new(Vec::new(), Compression::new(self.level)).finish()?;
            self.w.write_all(&empty)?;
        }
        self.w.flush()
    }
}

/// Encode one chunk of serialised records: an independent gzip member when
/// `gzip` is set, unchanged otherwise.
pub fn encode(raw: Vec<u8>, gzip: bool, level: u32) -> Vec<u8> {
    if !gzip || raw.is_empty() {
        return raw;
    }
    let mut enc = GzEncoder::new(Vec::with_capacity(raw.len() / 3 + 64), Compression::new(level));
    enc.write_all(&raw).expect("writing to a Vec cannot fail");
    enc.finish().expect("writing to a Vec cannot fail")
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Read;

    #[test]
    fn multi_member_round_trip() {
        let mut all = encode(b"@a\nAC\n+\nII\n".to_vec(), true, 4);
        all.extend(encode(b"@b\nGT\n+\nII\n".to_vec(), true, 4));
        let mut out = String::new();
        flate2::read::MultiGzDecoder::new(&all[..]).read_to_string(&mut out).unwrap();
        assert_eq!(out, "@a\nAC\n+\nII\n@b\nGT\n+\nII\n");
    }
}
