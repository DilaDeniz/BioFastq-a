//! PhiX spike-in detection.
//!
//! Illumina runs routinely carry 1–5 % (up to 50 % for low-diversity
//! libraries) of reads from the bacteriophage ΦX174 control library. They are
//! usually removed by the instrument software, but not always (e.g. reads
//! without an index, or runs demultiplexed with other tools). A read is called
//! PhiX when one of up to 4 24-mers spread along it
//! occurs in the ΦX174 genome (either strand). A random 24-mer matches the
//! ~10,800 genome k-mers with probability ≈ 4·10⁻¹¹, so false positives are
//! negligible, while a read with a sequencing error still matches through its
//! other windows.

use std::sync::OnceLock;

/// k-mer length (2 bits per base in a u64).
pub const K: usize = 24;
/// k-mers checked per read at most.
pub const MAX_WINDOWS: usize = 4;
const TABLE_BITS: u32 = 15;

/// Escherichia phage phiX174, complete genome (NCBI RefSeq NC_001422.1, 5,386 bp).
pub const PHIX174: &str = concat!(
    "GAGTTTTATCGCTTCCATGACGCAGAAGTTAACACTTTCGGATATTTCTGATGAGTCGAAAAATTATCTTGATAAAGCAGGAATTACTACTGCTTGTTTA",
    "CGAATTAAATCGAAGTGGACTGCTGGCGGAAAATGAGAAAATTCGACCTATCCTTGCGCAGCTCGAGAAGCTCTTACTTTGCGACCTTTCGCCATCAACT",
    "AACGATTCTGTCAAAAACTGACGCGTTGGATGAGGAGAAGTGGCTTAATATGCTTGGCACGTTCGTCAAGGACTGGTTTAGATATGAGTCACATTTTGTT",
    "CATGGTAGAGATTCTCTTGTTGACATTTTAAAAGAGCGTGGATTACTATCTGAGTCCGATGCTGTTCAACCACTAATAGGTAAGAAATCATGAGTCAAGT",
    "TACTGAACAATCCGTACGTTTCCAGACCGCTTTGGCCTCTATTAAGCTCATTCAGGCTTCTGCCGTTTTGGATTTAACCGAAGATGATTTCGATTTTCTG",
    "ACGAGTAACAAAGTTTGGATTGCTACTGACCGCTCTCGTGCTCGTCGCTGCGTTGAGGCTTGCGTTTATGGTACGCTGGACTTTGTGGGATACCCTCGCT",
    "TTCCTGCTCCTGTTGAGTTTATTGCTGCCGTCATTGCTTATTATGTTCATCCCGTCAACATTCAAACGGCCTGTCTCATCATGGAAGGCGCTGAATTTAC",
    "GGAAAACATTATTAATGGCGTCGAGCGTCCGGTTAAAGCCGCTGAATTGTTCGCGTTTACCTTGCGTGTACGCGCAGGAAACACTGACGTTCTTACTGAC",
    "GCAGAAGAAAACGTGCGTCAAAAATTACGTGCGGAAGGAGTGATGTAATGTCTAAAGGTAAAAAACGTTCTGGCGCTCGCCCTGGTCGTCCGCAGCCGTT",
    "GCGAGGTACTAAAGGCAAGCGTAAAGGCGCTCGTCTTTGGTATGTAGGTGGTCAACAATTTTAATTGCAGGGGCTTCGGCCCCTTACTTGAGGATAAATT",
    "ATGTCTAATATTCAAACTGGCGCCGAGCGTATGCCGCATGACCTTTCCCATCTTGGCTTCCTTGCTGGTCAGATTGGTCGTCTTATTACCATTTCAACTA",
    "CTCCGGTTATCGCTGGCGACTCCTTCGAGATGGACGCCGTTGGCGCTCTCCGTCTTTCTCCATTGCGTCGTGGCCTTGCTATTGACTCTACTGTAGACAT",
    "TTTTACTTTTTATGTCCCTCATCGTCACGTTTATGGTGAACAGTGGATTAAGTTCATGAAGGATGGTGTTAATGCCACTCCTCTCCCGACTGTTAACACT",
    "ACTGGTTATATTGACCATGCCGCTTTTCTTGGCACGATTAACCCTGATACCAATAAAATCCCTAAGCATTTGTTTCAGGGTTATTTGAATATCTATAACA",
    "ACTATTTTAAAGCGCCGTGGATGCCTGACCGTACCGAGGCTAACCCTAATGAGCTTAATCAAGATGATGCTCGTTATGGTTTCCGTTGCTGCCATCTCAA",
    "AAACATTTGGACTGCTCCGCTTCCTCCTGAGACTGAGCTTTCTCGCCAAATGACGACTTCTACCACATCTATTGACATTATGGGTCTGCAAGCTGCTTAT",
    "GCTAATTTGCATACTGACCAAGAACGTGATTACTTCATGCAGCGTTACCATGATGTTATTTCTTCATTTGGAGGTAAAACCTCTTATGACGCTGACAACC",
    "GTCCTTTACTTGTCATGCGCTCTAATCTCTGGGCATCTGGCTATGATGTTGATGGAACTGACCAAACGTCGTTAGGCCAGTTTTCTGGTCGTGTTCAACA",
    "GACCTATAAACATTCTGTGCCGCGTTTCTTTGTTCCTGAGCATGGCACTATGTTTACTCTTGCGCTTGTTCGTTTTCCGCCTACTGCGACTAAAGAGATT",
    "CAGTACCTTAACGCTAAAGGTGCTTTGACTTATACCGATATTGCTGGCGACCCTGTTTTGTATGGCAACTTGCCGCCGCGTGAAATTTCTATGAAGGATG",
    "TTTTCCGTTCTGGTGATTCGTCTAAGAAGTTTAAGATTGCTGAGGGTCAGTGGTATCGTTATGCGCCTTCGTATGTTTCTCCTGCTTATCACCTTCTTGA",
    "AGGCTTCCCATTCATTCAGGAACCGCCTTCTGGTGATTTGCAAGAACGCGTACTTATTCGCCACCATGATTATGACCAGTGTTTCCAGTCCGTTCAGTTG",
    "TTGCAGTGGAATAGTCAGGTTAAATTTAATGTGACCGTTTATCGCAATCTGCCGACCACTCGCGATTCAATCATGACTTCGTGATAAAAGATTGAGTGTG",
    "AGGTTATAACGCCGAAGCGGTAAAAATTTTAATTTTTGCCGCTGAGGGGTTGACCAAGCGAAGCGCGGTAGGTTTTCTGCTTAGGAGTTTAATCATGTTT",
    "CAGACTTTTATTTCTCGCCATAATTCAAACTTTTTTTCTGATAAGCTGGTTCTCACTTCTGTTACTCCAGCTTCTTCGGCACCTGTTTTACAGACACCTA",
    "AAGCTACATCGTCAACGTTATATTTTGATAGTTTGACGGTTAATGCTGGTAATGGTGGTTTTCTTCATTGCATTCAGATGGATACATCTGTCAACGCCGC",
    "TAATCAGGTTGTTTCTGTTGGTGCTGATATTGCTTTTGATGCCGACCCTAAATTTTTTGCCTGTTTGGTTCGCTTTGAGTCTTCTTCGGTTCCGACTACC",
    "CTCCCGACTGCCTATGATGTTTATCCTTTGAATGGTCGCCATGATGGTGGTTATTATACCGTCAAGGACTGTGTGACTATTGACGTCCTTCCCCGTACGC",
    "CGGGCAATAACGTTTATGTTGGTTTCATGGTTTGGTCTAACTTTACCGCTACTAAATGCCGCGGATTGGTTTCGCTGAATCAGGTTATTAAAGAGATTAT",
    "TTGTCTCCAGCCACTTAAGTGAGGTGATTTATGTTTGGTGCTATTGCTGGCGGTATTGCTTCTGCTCTTGCTGGTGGCGCCATGTCTAAATTGTTTGGAG",
    "GCGGTCAAAAAGCCGCCTCCGGTGGCATTCAAGGTGATGTGCTTGCTACCGATAACAATACTGTAGGCATGGGTGATGCTGGTATTAAATCTGCCATTCA",
    "AGGCTCTAATGTTCCTAACCCTGATGAGGCCGCCCCTAGTTTTGTTTCTGGTGCTATGGCTAAAGCTGGTAAAGGACTTCTTGAAGGTACGTTGCAGGCT",
    "GGCACTTCTGCCGTTTCTGATAAGTTGCTTGATTTGGTTGGACTTGGTGGCAAGTCTGCCGCTGATAAAGGAAAGGATACTCGTGATTATCTTGCTGCTG",
    "CATTTCCTGAGCTTAATGCTTGGGAGCGTGCTGGTGCTGATGCTTCCTCTGCTGGTATGGTTGACGCCGGATTTGAGAATCAAAAAGAGCTTACTAAAAT",
    "GCAACTGGACAATCAGAAAGAGATTGCCGAGATGCAAAATGAGACTCAAAAAGAGATTGCTGGCATTCAGTCGGCGACTTCACGCCAGAATACGAAAGAC",
    "CAGGTATATGCACAAAATGAGATGCTTGCTTATCAACAGAAGGAGTCTACTGCTCGCGTTGCGTCTATTATGGAAAACACCAATCTTTCCAAGCAACAGC",
    "AGGTTTCCGAGATTATGCGCCAAATGCTTACTCAAGCTCAAACGGCTGGTCAGTATTTTACCAATGACCAAATCAAAGAAATGACTCGCAAGGTTAGTGC",
    "TGAGGTTGACTTAGTTCATCAGCAAACGCAGAATCAGCGGTATGGCTCTTCTCATATTGGCGCTACTGCAAAGGATATTTCTAATGTCGTCACTGATGCT",
    "GCTTCTGGTGTGGTTGATATTTTTCATGGTATTGATAAAGCTGTTGCCGATACTTGGAACAATTTCTGGAAAGACGGTAAAGCTGATGGTATTGGCTCTA",
    "ATTTGTCTAGGAAATAACCGTCAGGATTGACACCCTCCCAATTGTATGTTTTCATGCCTCCAAATCTTGGAGGCTTTTTTATGGTTCGTTCTTATTACCC",
    "TTCTGAATGTCACGCTGATTATTTTGACTTTGAGCGTATCGAGGCTCTTAAACCTGCTATTGAGGCTTGTGGCATTTCTACTCTTTCTCAATCCCCAATG",
    "CTTGGCTTCCATAAGCAGATGGATAACCGCATCAAGCTCTTGGAAGAGATTCTGTCTTTTCGTATGCAGGGCGTTGAGTTCGATAATGGTGATATGTATG",
    "TTGACGGCCATAAGGCTGCTTCTGACGTTCGTGATGAGTTTGTATCTGTTACTGAGAAGTTAATGGATGAATTGGCACAATGCTACAATGTGCTCCCCCA",
    "ACTTGATATTAATAACACTATAGACCACCGCCCCGAAGGGGACGAAAAATGGTTTTTAGAGAACGAGAAGACGGTTACGCAGTTTTGCCGCAAGCTGGCT",
    "GCTGAACGCCCTCTTAAGGATATTCGCGATGAGTATAATTACCCCAAAAAGAAAGGTATTAAGGATGAGTGTTCAAGATTGCTGGAGGCCTCCACTATGA",
    "AATCGCGTAGAGGCTTTGCTATTCAGCGTTTGATGAATGCAATGCGACAGGCTCATGCTGATGGTTGGTTTATCGTTTTTGACACTCTCACGTTGGCTGA",
    "CGACCGATTAGAGGCGTTTTATGATAATCCCAATGCTTTGCGTGACTATTTTCGTGATATTGGTCGTATGGTTCTTGCTGCCGAGGGTCGCAAGGCTAAT",
    "GATTCACACGCCGACTGCTATCAGTATTTTTGTGTGCCTGAGTATGGTACAGCTAATGGCCGTCTTCATTTCCATGCGGTGCACTTTATGCGGACACTTC",
    "CTACAGGTAGCGTTGACCCTAATTTTGGTCGTCGGGTACGCAATCGCCGCCAGTTAAATAGCTTGCAAAATACGTGGCCTTATGGTTACAGTATGCCCAT",
    "CGCAGTTCGCTACACGCAGGACGCTTTTTCACGTTCTGGTTGGTTGTGGCCTGTTGATGCTAAAGGTGAGCCGCTTAAAGCTACCAGTTATATGGCTGTT",
    "GGTTTCTATGTGGCTAAATACGTTAACAAAAAGTCAGATATGGACCTTGCTGCTAAAGGTCTAGGAGCTAAAGAATGGAACAACTCACTAAAAACCAAGC",
    "TGTCGCTACTTCCCAAGAAGCTGTTCAGAATCAGAATGAGCCGCAACTTCGGGATGAAAATGCTCACAATGACAAATCTGTCCACGGAGTGCTTAATCCA",
    "ACTTACCAAGCTGGGTTACGACGCGACGCCGTTCAACCAGATATTGAAGCAGAACGCAAAAAGAGAGATGAGATTGAGGCTGGGAAAAGTTACTGTAGCC",
    "GACGTTTTGGCGGCGCAACCTGTGACGACAAATCTGCTCAAATTTATGCGCGCTTCGATAAAAATGATTGGCGTATCCAACCTGCA",
);

/// 2-bit code of A/C/G/T (either case); 4 for anything else.
const CODE: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b'a' as usize] = 0;
    t[b'c' as usize] = 1;
    t[b'g' as usize] = 2;
    t[b't' as usize] = 3;
    t
};

/// 2-bit encoding of `s[..K]`, or `None` if it holds a non-ACGT base.
#[inline]
fn encode(s: &[u8]) -> Option<u64> {
    // Four independent 6-base lanes (shorter dependency chains than one 24-base one).
    const L: usize = K / 4;
    let s: &[u8; K] = s[..K].try_into().expect("K bases");
    let mut lanes = [0u64; 4];
    let mut bad = 0u8;
    for i in 0..L {
        for (l, v) in lanes.iter_mut().enumerate() {
            let c = CODE[s[l * L + i] as usize];
            bad |= c;
            *v = (*v << 2) | (c & 3) as u64;
        }
    }
    let v = lanes.iter().fold(0u64, |acc, &x| (acc << (2 * L)) | x);
    (bad & 4 == 0).then_some(v)
}

#[inline]
fn slot(kmer: u64) -> usize {
    (kmer.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> (64 - TABLE_BITS)) as usize
}

/// Bits of the L1-resident prefilter (2^18 bits = 32 KiB; ~4% of them set).
const FILTER_BITS: u32 = 18;

#[inline]
fn filter_bit(kmer: u64) -> usize {
    (kmer.wrapping_mul(0xD6E8_FEB8_6659_FD93) >> (64 - FILTER_BITS)) as usize
}

/// The genome's k-mers (both strands): a one-hash bit filter that rejects
/// almost every other k-mer from L1 cache, and an open-addressing set
/// (k-mer + 1 per slot) that settles the rest.
struct Index {
    filter: Vec<u64>,
    table: Vec<u64>,
}

fn index() -> &'static Index {
    static INDEX: OnceLock<Index> = OnceLock::new();
    INDEX.get_or_init(|| {
        let table = build_table();
        let mut filter = vec![0u64; 1 << (FILTER_BITS - 6)];
        for &v in table.iter().filter(|&&v| v != 0) {
            let b = filter_bit(v - 1);
            filter[b >> 6] |= 1 << (b & 63);
        }
        Index { filter, table }
    })
}

fn build_table() -> Vec<u64> {
    let mut t = vec![0u64; 1 << TABLE_BITS];
    let mask = (1usize << TABLE_BITS) - 1;
    let fwd = PHIX174.as_bytes();
    // The genome is circular: append its first K − 1 bases.
    let mut circ = fwd.to_vec();
    circ.extend_from_slice(&fwd[..K - 1]);
    let rc: Vec<u8> = circ
        .iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect();
    for seq in [&circ, &rc] {
        for w in seq.windows(K) {
            let Some(k) = encode(w) else { continue };
            let mut i = slot(k);
            while t[i] != 0 && t[i] != k + 1 {
                i = (i + 1) & mask;
            }
            t[i] = k + 1;
        }
    }
    t
}

#[inline]
fn contains(ix: &Index, kmer: u64) -> bool {
    let b = filter_bit(kmer);
    if ix.filter[b >> 6] & (1 << (b & 63)) == 0 {
        return false;
    }
    let t = &ix.table;
    let mask = t.len() - 1;
    let mut i = slot(kmer);
    loop {
        match t[i] {
            0 => return false,
            v if v == kmer + 1 => return true,
            _ => i = (i + 1) & mask,
        }
    }
}

/// True if the read looks like a PhiX read.
#[inline]
pub fn is_phix(seq: &[u8]) -> bool {
    if seq.len() < K {
        return false;
    }
    let ix = index();
    // Windows spread evenly from the first to the last base (overlapping
    // only when the read is shorter than MAX_WINDOWS k-mers).
    let span = seq.len() - K;
    let n = (seq.len() / K).clamp(1, MAX_WINDOWS);
    let step = if n > 1 { span / (n - 1) } else { 0 };
    (0..n).any(|w| {
        let start = if w + 1 == n { span } else { w * step };
        encode(&seq[start..]).is_some_and(|k| contains(ix, k))
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::overlap::revcomp_into;

    #[test]
    fn genome_is_intact() {
        assert_eq!(PHIX174.len(), 5386);
        assert!(PHIX174.starts_with("GAGTTTTATCGCTTCCATGAC"));
        let gc = PHIX174.bytes().filter(|b| matches!(b, b'G' | b'C')).count() as f64 / 5386.0;
        assert!((gc - 0.4476).abs() < 0.001, "{gc}");
    }

    #[test]
    fn detects_phix_reads_on_both_strands() {
        let g = PHIX174.as_bytes();
        let read = &g[1000..1101];
        assert!(is_phix(read));
        let mut rc = Vec::new();
        revcomp_into(read, &mut rc);
        assert!(is_phix(&rc));
        // Across the origin of the circular genome.
        let mut wrap = g[5340..].to_vec();
        wrap.extend_from_slice(&g[..60]);
        assert!(is_phix(&wrap));
        // Lower case and a sequencing error in the first window.
        let mut err = read.to_ascii_lowercase();
        err[3] = if err[3] == b'a' { b'c' } else { b'a' };
        assert!(is_phix(&err));
    }

    #[test]
    fn ignores_other_sequence() {
        let human =
            b"GATCACAGGTCTATCACCCTATTAACCACTCACGGGAGCTCTCCATGCATTTGGTATTTTCGTCTGGGGGGTATGCACGCGATAGCATTGCGAGACGCTG";
        assert!(!is_phix(human));
        assert!(!is_phix(b"ACGT"));
        assert!(!is_phix(&[b'N'; 150]));
        let mut x = 99u64;
        let random: Vec<u8> = (0..10_000)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect();
        assert_eq!(random.chunks(100).filter(|r| is_phix(r)).count(), 0);
    }
}
