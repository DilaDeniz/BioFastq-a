//! Mergeable per-read statistics accumulator.
//!
//! [`ReadStats`] is owned by one worker for one chunk of reads and merged
//! afterwards. Per-position arrays grow lazily to the longest read seen (capped
//! at [`MAX_QUAL_POSITION`]), so short-read data never touches — or zeroes —
//! memory for 2 000 positions. Base composition and GC are counted in a single
//! table-driven pass; quality statistics come from one sequential sum and one
//! histogram scatter per base.

use std::collections::HashMap;

use crate::core::trim::expected_errors;
use crate::types::{EE_BIN_EDGES, EE_BIN_LABELS, KMER_K, MAX_QUAL_POSITION, PHRED_BUCKETS};

/// Exact length histogram size; longer reads go to an overflow map.
pub const LEN_HIST_CAP: usize = 10_000;

/// Base → one in the 12-bit field of its index (see [`BASE_LUT`]), so a
/// read's base counts accumulate in a register: five fields of a `u64`.
static BASE_PACK: [u64; 256] = {
    let mut t = [0u64; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = 1 << (12 * BASE_LUT[i] as u32);
        i += 1;
    }
    t
};
/// Bases per packed accumulation (keeps every 12-bit field from overflowing).
const PACK_SPAN: usize = 4095;

#[inline(always)]
fn unpack_into(packed: u64, counts: &mut [u64; 5]) {
    for (k, c) in counts.iter_mut().enumerate() {
        *c += (packed >> (12 * k)) & 0xFFF;
    }
}

/// Base → index: A=0 C=1 G=2 T=3 other=4.
pub static BASE_LUT: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t
};

const KMER_MASK: usize = (1 << (2 * KMER_K)) - 1;
pub const KMER_TABLE: usize = 1 << (2 * KMER_K);

/// Quality summary of one read returned by [`ReadStats::add`].
#[derive(Clone, Copy, Debug, Default)]
pub struct ReadSummary {
    pub qual_sum: u64,
    pub qual_len: usize,
}

impl ReadSummary {
    pub fn mean_quality(&self) -> Option<f32> {
        (self.qual_len > 0).then(|| self.qual_sum as f32 / self.qual_len as f32)
    }
}

#[derive(Clone, Debug)]
pub struct ReadStats {
    pub reads: u64,
    pub bases: u64,
    /// A, C, G, T, other (N) counts over all bases.
    pub base_counts: [u64; 5],
    pub qual_sum: u64,
    pub qual_bases: u64,
    pub min_len: u64,
    pub max_len: u64,
    pub len_hist: Vec<u64>,
    pub len_overflow: HashMap<u64, u64>,
    pub pos_qual_sum: Vec<u64>,
    pub pos_qual_hist: Vec<[u64; PHRED_BUCKETS]>,
    pub pos_base: Vec<[u64; 5]>,
    /// Phred histogram of bases beyond MAX_QUAL_POSITION.
    pub tail_qual_hist: [u64; PHRED_BUCKETS],
    /// Reads per floor(mean Phred).
    pub read_mean_q_hist: [u64; PHRED_BUCKETS],
    /// Reads per GC% of called bases.
    pub gc_hist: [u64; 101],
    pub ee_hist: [u64; EE_BIN_LABELS.len()],
    /// (phred_sum, bases) per 100-bp read-length bin.
    pub qual_by_len_bin: [(u64, u64); 21],
    /// Reads containing ≥ 1 adapter seed.
    pub adapter_reads: u64,
    pub adapter_reads_by: Vec<u64>,
    pub adapter_pos_by: Vec<Vec<u64>>,
    /// 4^k k-mer counts (empty = disabled).
    pub kmers: Vec<u64>,
}

impl ReadStats {
    pub fn new(n_adapters: usize, kmers: bool) -> Self {
        Self {
            reads: 0,
            bases: 0,
            base_counts: [0; 5],
            qual_sum: 0,
            qual_bases: 0,
            min_len: u64::MAX,
            max_len: 0,
            len_hist: Vec::new(),
            len_overflow: HashMap::new(),
            pos_qual_sum: Vec::new(),
            pos_qual_hist: Vec::new(),
            pos_base: Vec::new(),
            tail_qual_hist: [0; PHRED_BUCKETS],
            read_mean_q_hist: [0; PHRED_BUCKETS],
            gc_hist: [0; 101],
            ee_hist: [0; EE_BIN_LABELS.len()],
            qual_by_len_bin: [(0, 0); 21],
            adapter_reads: 0,
            adapter_reads_by: vec![0; n_adapters],
            adapter_pos_by: vec![Vec::new(); n_adapters],
            kmers: if kmers { vec![0; KMER_TABLE] } else { Vec::new() },
        }
    }

    #[inline]
    fn ensure_base_pos(&mut self, n: usize) {
        if self.pos_base.len() < n {
            self.pos_base.resize(n, [0; 5]);
        }
    }

    #[inline]
    fn ensure_qual_pos(&mut self, n: usize) {
        if self.pos_qual_sum.len() < n {
            self.pos_qual_sum.resize(n, 0);
            self.pos_qual_hist.resize(n, [0; PHRED_BUCKETS]);
        }
    }

    /// Account one read. `adapter` = (adapter index, start position).
    #[inline]
    pub fn add(&mut self, seq: &[u8], qual: Option<&[u8]>, adapter: Option<(usize, usize)>) -> ReadSummary {
        let len = seq.len();
        self.reads += 1;
        self.bases += len as u64;
        let l64 = len as u64;
        self.min_len = self.min_len.min(l64);
        self.max_len = self.max_len.max(l64);
        if len < LEN_HIST_CAP {
            if self.len_hist.len() <= len {
                self.len_hist.resize(len + 1, 0);
            }
            self.len_hist[len] += 1;
        } else {
            *self.len_overflow.entry(l64).or_insert(0) += 1;
        }

        // --- Base composition: one table-driven pass ---
        let cap = len.min(MAX_QUAL_POSITION);
        self.ensure_base_pos(cap);
        let mut counts = [0u64; 5];
        {
            const _: () = assert!(MAX_QUAL_POSITION <= PACK_SPAN);
            let mut packed = 0u64;
            let pb = &mut self.pos_base[..cap];
            for (slot, &b) in pb.iter_mut().zip(&seq[..cap]) {
                slot[BASE_LUT[b as usize] as usize] += 1;
                packed += BASE_PACK[b as usize];
            }
            unpack_into(packed, &mut counts);
        }
        for part in seq[cap..].chunks(PACK_SPAN) {
            unpack_into(part.iter().map(|&b| BASE_PACK[b as usize]).sum(), &mut counts);
        }
        for (d, s) in self.base_counts.iter_mut().zip(counts) {
            *d += s;
        }
        let called = l64 - counts[4];
        if let Some(pct) = ((counts[1] + counts[2]) * 100 + called / 2).checked_div(called) {
            self.gc_hist[pct as usize] += 1;
        }

        // --- Quality: per-position sums and histograms in one pass ---
        let mut summary = ReadSummary::default();
        if let Some(q) = qual {
            let n = q.len();
            let qcap = n.min(MAX_QUAL_POSITION);
            self.ensure_qual_pos(qcap);
            let mut sum = 0u64;
            {
                let qs = &mut self.pos_qual_sum[..qcap];
                let qh = &mut self.pos_qual_hist[..qcap];
                for ((d, h), &b) in qs.iter_mut().zip(qh.iter_mut()).zip(&q[..qcap]) {
                    let v = b.saturating_sub(33);
                    *d += v as u64;
                    sum += v as u64;
                    h[(v as usize).min(PHRED_BUCKETS - 1)] += 1;
                }
            }
            for &b in &q[qcap..] {
                let v = b.saturating_sub(33);
                sum += v as u64;
                self.tail_qual_hist[(v as usize).min(PHRED_BUCKETS - 1)] += 1;
            }
            summary = ReadSummary { qual_sum: sum, qual_len: n };
            self.qual_sum += sum;
            self.qual_bases += n as u64;
            if n > 0 {
                self.read_mean_q_hist[((sum / n as u64) as usize).min(PHRED_BUCKETS - 1)] += 1;
                let bin = (n / 100).min(20);
                self.qual_by_len_bin[bin].0 += sum;
                self.qual_by_len_bin[bin].1 += n as u64;
            }
            let ee = expected_errors(q);
            let bin = EE_BIN_EDGES.iter().position(|&edge| ee < edge).unwrap_or(EE_BIN_EDGES.len());
            self.ee_hist[bin] += 1;
        }

        // --- Adapters ---
        if let Some((idx, pos)) = adapter {
            self.adapter_reads += 1;
            if idx < self.adapter_reads_by.len() {
                self.adapter_reads_by[idx] += 1;
                let p = pos.min(MAX_QUAL_POSITION - 1);
                let v = &mut self.adapter_pos_by[idx];
                if v.len() <= p {
                    v.resize(p + 1, 0);
                }
                v[p] += 1;
            }
        }

        // --- k-mers (rolling 2-bit encoding) ---
        if !self.kmers.is_empty() {
            let mut h = 0usize;
            let mut valid = 0usize;
            for &b in seq {
                let v = BASE_LUT[b as usize] as usize;
                if v > 3 {
                    valid = 0;
                    continue;
                }
                h = ((h << 2) | v) & KMER_MASK;
                valid += 1;
                if valid >= KMER_K {
                    self.kmers[h] += 1;
                }
            }
        }
        summary
    }

    pub fn merge(&mut self, o: &ReadStats) {
        self.reads += o.reads;
        self.bases += o.bases;
        for i in 0..5 {
            self.base_counts[i] += o.base_counts[i];
        }
        self.qual_sum += o.qual_sum;
        self.qual_bases += o.qual_bases;
        self.min_len = self.min_len.min(o.min_len);
        self.max_len = self.max_len.max(o.max_len);
        add_vec(&mut self.len_hist, &o.len_hist);
        for (&k, &v) in &o.len_overflow {
            *self.len_overflow.entry(k).or_insert(0) += v;
        }
        add_vec(&mut self.pos_qual_sum, &o.pos_qual_sum);
        if self.pos_qual_hist.len() < o.pos_qual_hist.len() {
            self.pos_qual_hist.resize(o.pos_qual_hist.len(), [0; PHRED_BUCKETS]);
        }
        for (d, s) in self.pos_qual_hist.iter_mut().zip(&o.pos_qual_hist) {
            for j in 0..PHRED_BUCKETS {
                d[j] += s[j];
            }
        }
        if self.pos_base.len() < o.pos_base.len() {
            self.pos_base.resize(o.pos_base.len(), [0; 5]);
        }
        for (d, s) in self.pos_base.iter_mut().zip(&o.pos_base) {
            for j in 0..5 {
                d[j] += s[j];
            }
        }
        add_arr(&mut self.tail_qual_hist, &o.tail_qual_hist);
        add_arr(&mut self.read_mean_q_hist, &o.read_mean_q_hist);
        add_arr(&mut self.gc_hist, &o.gc_hist);
        add_arr(&mut self.ee_hist, &o.ee_hist);
        for (d, s) in self.qual_by_len_bin.iter_mut().zip(&o.qual_by_len_bin) {
            d.0 += s.0;
            d.1 += s.1;
        }
        self.adapter_reads += o.adapter_reads;
        add_vec(&mut self.adapter_reads_by, &o.adapter_reads_by);
        if self.adapter_pos_by.len() < o.adapter_pos_by.len() {
            self.adapter_pos_by.resize(o.adapter_pos_by.len(), Vec::new());
        }
        for (d, s) in self.adapter_pos_by.iter_mut().zip(&o.adapter_pos_by) {
            add_vec(d, s);
        }
        add_vec(&mut self.kmers, &o.kmers);
    }

    /// Phred histogram over all bases.
    pub fn global_qual_hist(&self) -> [u64; PHRED_BUCKETS] {
        let mut h = self.tail_qual_hist;
        for p in &self.pos_qual_hist {
            for j in 0..PHRED_BUCKETS {
                h[j] += p[j];
            }
        }
        h
    }

    /// Bases with Phred ≥ q.
    pub fn bases_at_least(&self, hist: &[u64; PHRED_BUCKETS], q: usize) -> u64 {
        hist[q..].iter().sum()
    }
}

#[inline]
fn add_vec(dst: &mut Vec<u64>, src: &[u64]) {
    if dst.len() < src.len() {
        dst.resize(src.len(), 0);
    }
    for (d, s) in dst.iter_mut().zip(src) {
        *d += s;
    }
}

#[inline]
fn add_arr<const N: usize>(dst: &mut [u64; N], src: &[u64; N]) {
    for i in 0..N {
        dst[i] += src[i];
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hand_checked_fixture() {
        // read1 ACGT×5 Q40, read2 GC×10 Q20, read3 N×20 Q40, read4 A×20 Q0
        let mut s = ReadStats::new(0, true);
        s.add(b"ACGTACGTACGTACGTACGT", Some(&[b'I'; 20]), None);
        s.add(b"GCGCGCGCGCGCGCGCGCGC", Some(&[b'5'; 20]), None);
        s.add(b"NNNNNNNNNNNNNNNNNNNN", Some(&[b'I'; 20]), None);
        s.add(b"AAAAAAAAAAAAAAAAAAAA", Some(&[b'!'; 20]), None);
        assert_eq!(s.reads, 4);
        assert_eq!(s.bases, 80);
        assert_eq!(s.base_counts[1] + s.base_counts[2], 30);
        assert_eq!(s.base_counts[4], 20);
        assert_eq!(s.qual_sum, 2000);
        let h = s.global_qual_hist();
        assert_eq!(s.bases_at_least(&h, 20), 60);
        assert_eq!(s.bases_at_least(&h, 30), 40);
        // Per-read GC over called bases: 50%, 100%, (all-N skipped), 0%.
        assert_eq!(s.gc_hist[50], 1);
        assert_eq!(s.gc_hist[100], 1);
        assert_eq!(s.gc_hist[0], 1);
        assert_eq!(s.gc_hist.iter().sum::<u64>(), 3);
        assert_eq!(s.read_mean_q_hist[40], 2);
        assert_eq!(s.pos_base.len(), 20);
        // 16 five-mers per 20bp read, none for the all-N read.
        assert_eq!(s.kmers.iter().sum::<u64>(), 48);
    }

    #[test]
    fn merge_is_additive() {
        let mut a = ReadStats::new(1, false);
        let mut b = ReadStats::new(1, false);
        a.add(b"ACGT", Some(b"IIII"), Some((0, 2)));
        b.add(b"ACGTACGTAC", Some(b"IIIIIIIIII"), None);
        let mut m = a.clone();
        m.merge(&b);
        assert_eq!(m.reads, 2);
        assert_eq!(m.min_len, 4);
        assert_eq!(m.max_len, 10);
        assert_eq!(m.pos_base.len(), 10);
        assert_eq!(m.pos_base[0][0], 2);
        assert_eq!(m.adapter_pos_by[0][2], 1);
        assert_eq!(m.len_hist[4] + m.len_hist[10], 2);
    }
}
