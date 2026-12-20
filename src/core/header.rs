//! Read-header parsing: Illumina (lane / tile / index / chastity flag),
//! Oxford Nanopore (channel / start time) and platform detection.
//!
//! All parsers work on raw bytes and never allocate: they run once per read in
//! the hot path when the corresponding module is enabled.

/// Fields of an Illumina read name.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct IlluminaFields<'a> {
    pub lane: u32,
    pub tile: u32,
    /// `Some(true)` when the comment flags the read as filtered (`1:Y:0:…`).
    pub filtered: Option<bool>,
    /// Index / barcode sequence from the comment (`1:N:0:ACGTACGT+TTGCAAGC`).
    pub index: Option<&'a [u8]>,
    /// Cluster position on the tile (`x`, `y` fields of the name).
    pub x: u32,
    pub y: u32,
}

#[inline]
fn parse_u32(b: &[u8]) -> Option<u32> {
    if b.is_empty() || b.len() > 9 {
        return None;
    }
    let mut v = 0u32;
    for &c in b {
        if !c.is_ascii_digit() {
            return None;
        }
        v = v * 10 + (c - b'0') as u32;
    }
    Some(v)
}

/// Write `id` to `out` with `:PREFIX_UMI` appended to the read name (the part
/// before the first whitespace). A trailing `/1` or `/2` mate suffix stays at
/// the end so mates still pair up: `r7/1 x` → `r7:UMI_ACGT/1 x`.
pub fn append_umi(id: &[u8], prefix: &str, umi: &[u8], out: &mut Vec<u8>) {
    let (name, comment) = split_name(id);
    let (base, mate) = match name {
        [.., b'/', b'1' | b'2'] => name.split_at(name.len() - 2),
        _ => (name, &[][..]),
    };
    out.clear();
    out.reserve(id.len() + prefix.len() + umi.len() + 2);
    out.extend_from_slice(base);
    out.push(b':');
    if !prefix.is_empty() {
        out.extend_from_slice(prefix.as_bytes());
        out.push(b'_');
    }
    out.extend_from_slice(umi);
    out.extend_from_slice(mate);
    if name.len() < id.len() {
        out.push(id[name.len()]);
        out.extend_from_slice(comment);
    }
}

/// Split a header into (name, comment) at the first whitespace.
#[inline]
pub fn split_name(id: &[u8]) -> (&[u8], &[u8]) {
    match id.iter().position(|b| *b == b' ' || *b == b'\t') {
        Some(p) => (&id[..p], &id[p + 1..]),
        None => (id, &[]),
    }
}

/// Parse Illumina CASAVA 1.8+ (`inst:run:flowcell:lane:tile:x:y [read:filt:ctrl:index]`)
/// and pre-1.8 (`inst:lane:tile:x:y#index/read`) read names, including names
/// rewritten by the SRA / ENA (`ERR194147.1 HSQ1004:134:C0D8DACXX:1:1104:3874:86238/1`),
/// where the original Illumina name follows the accession.
pub fn parse_illumina(id: &[u8]) -> Option<IlluminaFields<'_>> {
    let (name, comment) = split_name(id);
    if let Some(f) = parse_illumina_name(name, comment) {
        return Some(f);
    }
    if comment.is_empty() {
        return None;
    }
    let (inner, rest) = split_name(comment);
    parse_illumina_name(strip_mate(inner), rest)
}

/// `name` without a trailing `/1` or `/2`.
#[inline]
fn strip_mate(name: &[u8]) -> &[u8] {
    match name {
        [rest @ .., b'/', b'1' | b'2'] => rest,
        _ => name,
    }
}

fn parse_illumina_name<'a>(name: &'a [u8], comment: &'a [u8]) -> Option<IlluminaFields<'a>> {
    // One pass: field boundaries (at most 7 fields → 6 colons).
    let mut cols = [0usize; 6];
    let mut n = 0;
    for (i, &b) in name.iter().enumerate() {
        if b == b':' {
            if n == cols.len() {
                return None;
            }
            cols[n] = i;
            n += 1;
        }
    }
    let field = |k: usize| -> &'a [u8] {
        let s = if k == 0 { 0 } else { cols[k - 1] + 1 };
        let e = if k < n { cols[k] } else { name.len() };
        &name[s..e]
    };
    let (lane, tile, x, y, mut index) = match n {
        6 => (parse_u32(field(3))?, parse_u32(field(4))?, parse_u32(field(5))?, parse_u32(strip_mate(field(6)))?, None),
        4 => {
            // Old style: y may carry "#index/1".
            let y = field(4);
            let digits = y.iter().position(|&b| b == b'#' || b == b'/').unwrap_or(y.len());
            let idx = y.iter().position(|&b| b == b'#').map(|p| {
                let rest = &y[p + 1..];
                let end = rest.iter().position(|&b| b == b'/').unwrap_or(rest.len());
                &rest[..end]
            });
            (
                parse_u32(field(1))?,
                parse_u32(field(2))?,
                parse_u32(field(3))?,
                parse_u32(&y[..digits])?,
                idx.filter(|s| !s.is_empty() && *s != b"0"),
            )
        }
        _ => return None,
    };
    let (filtered, ix) = if comment.is_empty() { (None, None) } else { casava_comment(comment) };
    if ix.is_some() {
        index = ix;
    }
    Some(IlluminaFields { lane, tile, filtered, index, x, y })
}

/// Chastity flag and index of a CASAVA 1.8 comment (`1:N:0:ACGTACGT+TTGCAAGC`).
fn casava_comment(comment: &[u8]) -> (Option<bool>, Option<&[u8]>) {
    let mut parts = comment.split(|&b| b == b':');
    let _read = parts.next();
    let Some(f) = parts.next() else { return (None, None) };
    let filtered = match f {
        b"Y" => Some(true),
        b"N" => Some(false),
        _ => None,
    };
    let _control = parts.next();
    let index = parts
        .next()
        .map(|ix| ix.split(|&b| b == b' ' || b == b'\t').next().unwrap_or(ix))
        .filter(|ix| filtered.is_some() && !ix.is_empty() && ix.iter().all(|b| b.is_ascii_alphabetic() || *b == b'+'));
    (filtered, index)
}

/// Index (barcode) sequence of a read, whatever the shape of its name: the
/// fourth field of a CASAVA 1.8 comment (`r1 1:N:0:ACGT`) or a pre-1.8
/// `#ACGT/1` suffix. Used as the UMI with `--umi index`.
pub fn read_index(id: &[u8]) -> Option<&[u8]> {
    if let Some(f) = parse_illumina(id) {
        return f.index;
    }
    let (name, comment) = split_name(id);
    if let (_, Some(ix)) = casava_comment(comment) {
        return Some(ix);
    }
    let p = name.iter().rposition(|&b| b == b'#')?;
    let rest = &name[p + 1..];
    let ix = &rest[..rest.iter().position(|&b| b == b'/').unwrap_or(rest.len())];
    (!ix.is_empty() && ix != b"0" && ix.iter().all(|b| b.is_ascii_alphabetic() || *b == b'+')).then_some(ix)
}

fn find(hay: &[u8], needle: &[u8]) -> Option<usize> {
    memchr::memmem::find(hay, needle)
}

/// Parse `ch=<N>` (as a whitespace-delimited token) from an ONT read header.
pub fn parse_ont_channel(id: &[u8]) -> Option<u32> {
    let start = if id.starts_with(b"ch=") {
        3
    } else {
        find(id, b" ch=").map(|i| i + 4).or_else(|| find(id, b"\tch=").map(|i| i + 4))?
    };
    let rest = &id[start..];
    let end = rest.iter().position(|b| !b.is_ascii_digit()).unwrap_or(rest.len());
    parse_u32(&rest[..end])
}

/// Parse `start_time=YYYY-MM-DDTHH:MM:SS…` from an ONT header into Unix seconds.
pub fn parse_ont_start_time(id: &[u8]) -> Option<u64> {
    let idx = find(id, b"start_time=")?;
    let ts = &id[idx + 11..];
    if ts.len() < 19 {
        return None;
    }
    let num = |a: usize, b: usize| parse_u32(&ts[a..b]).map(|v| v as u64);
    let (year, month, day) = (num(0, 4)?, num(5, 7)?, num(8, 10)?);
    let (hour, min, sec) = (num(11, 13)?, num(14, 16)?, num(17, 19)?);
    if !(1..=12).contains(&month) || !(1..=31).contains(&day) || hour > 23 || min > 59 || sec > 60 {
        return None;
    }
    Some(days_from_civil(year, month, day)? * 86_400 + hour * 3600 + min * 60 + sec)
}

/// Days since 1970-01-01 (proleptic Gregorian, Howard Hinnant's algorithm).
fn days_from_civil(y: u64, m: u64, d: u64) -> Option<u64> {
    if y < 1970 {
        return None;
    }
    let y = if m <= 2 { y as i64 - 1 } else { y as i64 };
    let era = y.div_euclid(400);
    let yoe = y - era * 400;
    let mp = (m as i64 + 9) % 12;
    let doy = (153 * mp + 2) / 5 + d as i64 - 1;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    u64::try_from(era * 146_097 + doe - 719_468).ok()
}

/// True when the header looks like an ONT read (`ch=` and `start_time=`).
pub fn is_ont_header(id: &[u8]) -> bool {
    parse_ont_channel(id).is_some() && find(id, b"start_time=").is_some()
}

/// Sequencing platform guessed from a read name.
pub fn detect_platform(id: &[u8]) -> &'static str {
    let (name, comment) = split_name(id);
    if is_ont_header(id) {
        return "Oxford Nanopore";
    }
    if name.len() > 2 && name[0] == b'm' && name[1].is_ascii_digit() && name.contains(&b'/') {
        return "PacBio";
    }
    if is_mgi_name(name) {
        return "MGI / DNBSEQ";
    }
    if name.starts_with(b"SRR") || name.starts_with(b"ERR") || name.starts_with(b"DRR") {
        let inner = strip_mate(split_name(comment).0);
        if inner.iter().filter(|&&b| b == b':').count() == 6 && parse_illumina(id).is_some() {
            return "Illumina (SRA / ENA archive)";
        }
        return "SRA archive (platform unknown)";
    }
    let colons = name.iter().filter(|&&b| b == b':').count();
    if colons == 6 {
        return "Illumina (CASAVA 1.8+)";
    }
    if colons == 4 && (name.contains(&b'#') || comment.is_empty()) {
        return "Illumina (pre-CASAVA 1.8)";
    }
    "Unknown"
}

/// MGI names look like `V300012345L1C001R0010000001/1` (flowcell, lane, column, row).
fn is_mgi_name(name: &[u8]) -> bool {
    let Some(l) = name.iter().position(|&b| b == b'L') else { return false };
    if l < 4 || !name[l - 1].is_ascii_digit() {
        return false;
    }
    let rest = &name[l + 1..];
    rest.len() > 9
        && rest[0].is_ascii_digit()
        && rest[1] == b'C'
        && rest[2..5].iter().all(u8::is_ascii_digit)
        && rest[5] == b'R'
}

/// (instrument, run id, flowcell) from a CASAVA 1.8+ name.
pub fn illumina_run_info(id: &[u8]) -> Option<(String, String, String)> {
    let (name, comment) = split_name(id);
    let name = if name.contains(&b':') { name } else { strip_mate(split_name(comment).0) };
    let f: Vec<&[u8]> = name.split(|&b| b == b':').collect();
    if f.len() != 7 {
        return None;
    }
    let s = |b: &[u8]| String::from_utf8_lossy(b).into_owned();
    Some((s(f[0]), s(f[1]), s(f[2])))
}

/// Strip `/1`, `/2` and the comment from a read name, for R1/R2 name checks.
pub fn mate_base_name(id: &[u8]) -> &[u8] {
    let (name, _) = split_name(id);
    if name.len() > 2 && name[name.len() - 2] == b'/' && matches!(name[name.len() - 1], b'1' | b'2') {
        &name[..name.len() - 2]
    } else {
        name
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn casava18() {
        let f = parse_illumina(b"A00123:8:HFWV:2:1101:1000:2000 1:Y:0:ACGTACGT+TTGCAAGC").unwrap();
        assert_eq!((f.lane, f.tile), (2, 1101));
        assert_eq!(f.filtered, Some(true));
        assert_eq!(f.index.unwrap(), b"ACGTACGT+TTGCAAGC");
        assert_eq!((f.x, f.y), (1000, 2000));
        assert!(parse_illumina(b"SIM:1:FC:1:1:32:100").is_some());
        assert!(parse_illumina(b"read1").is_none());
        assert!(parse_illumina(b"read1 1:N:0:ACGT").is_none());
    }

    #[test]
    fn sra_archive_names() {
        let id = b"ERR194147.1 HSQ1004:134:C0D8DACXX:1:1104:3874:86238/1";
        let f = parse_illumina(id).unwrap();
        assert_eq!((f.lane, f.tile, f.x, f.y), (1, 1104, 3874, 86238));
        assert_eq!(detect_platform(id), "Illumina (SRA / ENA archive)");
        let (inst, run, fc) = illumina_run_info(id).unwrap();
        assert_eq!((inst.as_str(), run.as_str(), fc.as_str()), ("HSQ1004", "134", "C0D8DACXX"));
        assert!(parse_illumina(b"SRR123.1 1 length=150").is_none());
    }

    #[test]
    fn index_of_any_read_name() {
        assert_eq!(read_index(b"x 1:N:0:ACGT+TTGC").unwrap(), b"ACGT+TTGC");
        assert_eq!(read_index(b"A00123:8:HFWV:2:1101:1000:2000 1:N:0:GGCC").unwrap(), b"GGCC");
        assert_eq!(read_index(b"read7#ATCACG/1").unwrap(), b"ATCACG");
        assert_eq!(read_index(b"read7 1:N:0:12"), None);
        assert_eq!(read_index(b"read7#0/1"), None);
        assert_eq!(read_index(b"read7"), None);
    }

    #[test]
    fn umi_goes_into_the_read_name() {
        let mut out = Vec::new();
        append_umi(b"r7 1:N:0:ACGT", "UMI", b"GGTT", &mut out);
        assert_eq!(out, b"r7:UMI_GGTT 1:N:0:ACGT");
        append_umi(b"r7/2", "UMI", b"GGTT", &mut out);
        assert_eq!(out, b"r7:UMI_GGTT/2");
        append_umi(b"r7\tx", "", b"AC", &mut out);
        assert_eq!(out, b"r7:AC\tx");
    }

    #[test]
    fn old_illumina() {
        let f = parse_illumina(b"HWUSI-EAS100R:6:73:941:1973#ATCACG/1").unwrap();
        assert_eq!((f.lane, f.tile, f.x, f.y), (6, 73, 941, 1973));
        assert_eq!(f.index.unwrap(), b"ATCACG");
    }

    #[test]
    fn ont() {
        let id = b"0b1a runid=abc read=12 ch=417 start_time=2024-01-15T10:30:00Z flow_cell_id=FAX";
        assert_eq!(parse_ont_channel(id), Some(417));
        assert_eq!(parse_ont_start_time(id), Some(1_705_314_600));
        assert!(is_ont_header(id));
        assert_eq!(parse_ont_channel(b"x arch=5"), None);
        assert_eq!(detect_platform(id), "Oxford Nanopore");
    }

    #[test]
    fn platforms() {
        assert_eq!(detect_platform(b"A00123:8:HFWV:2:1101:1000:2000 1:N:0:AC"), "Illumina (CASAVA 1.8+)");
        assert_eq!(detect_platform(b"m64011_190830_220126/1/ccs"), "PacBio");
        assert_eq!(detect_platform(b"V300012345L1C001R0010000001/1"), "MGI / DNBSEQ");
        assert_eq!(detect_platform(b"SRR123.1 1 length=150"), "SRA archive (platform unknown)");
    }

    #[test]
    fn mate_names() {
        assert_eq!(mate_base_name(b"read7/1"), b"read7");
        assert_eq!(mate_base_name(b"read7 2:N:0:AC"), b"read7");
    }
}
