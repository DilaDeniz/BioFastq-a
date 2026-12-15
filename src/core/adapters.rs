//! Adapter library and matching.
//!
//! Detection uses a single Aho-Corasick automaton over the first
//! [`ADAPTER_MATCH_LEN`] bases of every adapter (built-in + custom), matched
//! case-insensitively in one pass over the read. When several adapters share
//! the same seed (e.g. TruSeq Read 1 / Read 2 both start `AGATCGGAAGAGC`) the
//! hit is attributed to the adapter whose full sequence extends the match
//! furthest.
//!
//! Trimming additionally recognises *partial* adapters at the very 3′ end of a
//! read (read suffix == adapter prefix, at least `min_overlap` bases), which a
//! seed-only search cannot see because the seed runs off the end of the read.

use aho_corasick::{AhoCorasick, AhoCorasickBuilder, MatchKind};

/// Number of leading adapter bases that must match exactly for a QC hit.
pub const ADAPTER_MATCH_LEN: usize = 11;

/// Built-in adapter definition.
pub struct AdapterDef {
    pub name: &'static str,
    pub seq: &'static [u8],
    /// Whether a partial (shorter than the seed) match at the read's 3′ end
    /// should be trimmed. Off for homopolymers, where a short tail match is
    /// meaningless, and for ONT adapters, which sit at the 5′ end.
    pub partial_3p: bool,
}

/// Built-in adapters screened in every run.
pub const BUILTIN_ADAPTERS: &[AdapterDef] = &[
    AdapterDef { name: "Illumina TruSeq Read 1", seq: b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC", partial_3p: true },
    AdapterDef { name: "Illumina TruSeq Read 2", seq: b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT", partial_3p: true },
    AdapterDef { name: "Illumina Nextera", seq: b"CTGTCTCTTATACACATCT", partial_3p: true },
    AdapterDef { name: "Illumina Small RNA 3'", seq: b"TGGAATTCTCGGGTGCCAAGG", partial_3p: true },
    AdapterDef { name: "MGI/DNBSEQ Read 1", seq: b"AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA", partial_3p: true },
    AdapterDef { name: "MGI/DNBSEQ Read 2", seq: b"AAGTCGGATCGTAGCCATGTCGTTCTGTGAGCCAAGGAGTTG", partial_3p: true },
    AdapterDef { name: "Poly-A", seq: b"AAAAAAAAAAAAAAAAAAAAAA", partial_3p: false },
    AdapterDef { name: "Poly-T", seq: b"TTTTTTTTTTTTTTTTTTTTTT", partial_3p: false },
    AdapterDef { name: "ONT Ligation (SQK-LSK)", seq: b"AATGTACTTCGTTCAGTTACGTATTGCT", partial_3p: false },
    AdapterDef { name: "ONT PCR (SQK-PCS)", seq: b"ACTTGCCTGTCGCTCTATCTTC", partial_3p: false },
    AdapterDef { name: "ONT Rapid (SQK-RAD)", seq: b"GCTTGGGTGTTTAACCTTTTTTCGCAACGGGT", partial_3p: false },
];

/// One adapter in a compiled [`AdapterSet`].
#[derive(Clone, Debug)]
pub struct Adapter {
    pub name: String,
    pub seq: Vec<u8>,
    pub partial_3p: bool,
}

/// Compiled set of adapters (built-ins + user supplied) with a shared automaton.
#[derive(Clone, Debug)]
pub struct AdapterSet {
    pub adapters: Vec<Adapter>,
    ac: Option<AhoCorasick>,
    /// For each adapter, every adapter index sharing the same seed (incl. itself).
    seed_groups: Vec<Vec<usize>>,
}

impl AdapterSet {
    /// Build from the built-in library plus custom sequences (named
    /// "Custom 1", "Custom 2", … in the order given).
    pub fn new(custom: &[Vec<u8>]) -> Self {
        let mut adapters: Vec<Adapter> = BUILTIN_ADAPTERS
            .iter()
            .map(|a| Adapter { name: a.name.to_string(), seq: a.seq.to_vec(), partial_3p: a.partial_3p })
            .collect();
        for (i, c) in custom.iter().enumerate() {
            let seq: Vec<u8> = c.iter().map(|b| b.to_ascii_uppercase()).filter(|b| b.is_ascii_alphabetic()).collect();
            if seq.is_empty() {
                continue;
            }
            adapters.push(Adapter { name: format!("Custom {}", i + 1), seq, partial_3p: true });
        }
        Self::from_adapters(adapters)
    }

    pub fn from_adapters(adapters: Vec<Adapter>) -> Self {
        let seeds: Vec<&[u8]> = adapters.iter().map(|a| &a.seq[..a.seq.len().min(ADAPTER_MATCH_LEN)]).collect();
        let ac = if seeds.is_empty() {
            None
        } else {
            Some(
                AhoCorasickBuilder::new()
                    .ascii_case_insensitive(true)
                    .match_kind(MatchKind::LeftmostFirst)
                    .build(&seeds)
                    .expect("adapter automaton"),
            )
        };
        let seed_groups = (0..adapters.len())
            .map(|i| (0..adapters.len()).filter(|&j| seeds[j].eq_ignore_ascii_case(seeds[i])).collect())
            .collect();
        Self { adapters, ac, seed_groups }
    }

    pub fn len(&self) -> usize {
        self.adapters.len()
    }

    pub fn is_empty(&self) -> bool {
        self.adapters.is_empty()
    }

    pub fn names(&self) -> Vec<String> {
        self.adapters.iter().map(|a| a.name.clone()).collect()
    }

    /// Leftmost full-seed adapter hit: `(position, adapter_index)`.
    #[inline]
    pub fn find(&self, seq: &[u8]) -> Option<(usize, usize)> {
        let m = self.ac.as_ref()?.find(seq)?;
        let pos = m.start();
        let group = &self.seed_groups[m.pattern().as_usize()];
        let idx = if group.len() == 1 {
            group[0]
        } else {
            // Disambiguate adapters sharing a seed by longest exact extension.
            let tail = &seq[pos..];
            *group
                .iter()
                .max_by_key(|&&j| {
                    let a = &self.adapters[j].seq;
                    let ext = tail.iter().zip(a.iter()).take_while(|(x, y)| x.eq_ignore_ascii_case(y)).count();
                    // Prefer longer extension; on ties prefer the lower index.
                    (ext, usize::MAX - j)
                })
                .unwrap()
        };
        Some((pos, idx))
    }

    /// `find(&seq[s..e])`, with the position relative to `s`. `known` is
    /// `find(seq)` when the caller already has it, which usually answers
    /// without a search: a seed inside `seq[s..e]` is also a seed of `seq`, and
    /// the leftmost seed of `seq` is the leftmost of `seq[s..e]` when it lies
    /// entirely inside it (adapters sharing a seed are re-searched, since their
    /// disambiguation looks past `e`).
    #[inline]
    pub fn find_in(
        &self,
        seq: &[u8],
        s: usize,
        e: usize,
        known: Option<Option<(usize, usize)>>,
    ) -> Option<(usize, usize)> {
        match known {
            Some(None) => None,
            Some(Some((p, i)))
                if p >= s
                    && self.seed_groups[i].len() == 1
                    && p + self.adapters[i].seq.len().min(ADAPTER_MATCH_LEN) <= e =>
            {
                Some((p - s, i))
            }
            _ => self.find(&seq[s..e]),
        }
    }

    /// Hit used for trimming: a full-seed hit anywhere, otherwise a partial
    /// adapter prefix occupying the read's 3′ end (≥ `min_overlap` bases).
    pub fn find_for_trim(&self, seq: &[u8], min_overlap: usize) -> Option<(usize, usize)> {
        self.find_for_trim_in(seq, 0, seq.len(), min_overlap, None)
    }

    /// [`Self::find_for_trim`] on `seq[s..e]` (position relative to `s`);
    /// `known` as in [`Self::find_in`].
    pub fn find_for_trim_in(
        &self,
        seq: &[u8],
        s: usize,
        e: usize,
        min_overlap: usize,
        known: Option<Option<(usize, usize)>>,
    ) -> Option<(usize, usize)> {
        if let Some(hit) = self.find_in(seq, s, e, known) {
            return Some(hit);
        }
        let seq = &seq[s..e];
        if min_overlap == 0 {
            return None;
        }
        let n = seq.len();
        let max_k = (ADAPTER_MATCH_LEN - 1).min(n);
        // Longest partial overlap first.
        for k in (min_overlap..=max_k).rev() {
            let suffix = &seq[n - k..];
            for (i, a) in self.adapters.iter().enumerate() {
                if a.partial_3p && a.seq.len() >= k && suffix.eq_ignore_ascii_case(&a.seq[..k]) {
                    return Some((n - k, i));
                }
            }
        }
        None
    }

    /// Name of the first adapter whose seed occurs in `seq`, for labelling
    /// overrepresented sequences.
    pub fn source_of(&self, seq: &[u8]) -> Option<&str> {
        self.find(seq).map(|(_, i)| self.adapters[i].name.as_str())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_truseq_and_disambiguates_read2() {
        let set = AdapterSet::new(&[]);
        let r1 = b"ACGTACGTACAGATCGGAAGAGCACACGTCTGAAC";
        let (pos, idx) = set.find(r1).unwrap();
        assert_eq!(pos, 10);
        assert_eq!(set.adapters[idx].name, "Illumina TruSeq Read 1");
        let r2 = b"ACGTACGTACAGATCGGAAGAGCGTCGTGTAGGG";
        let (_, idx2) = set.find(r2).unwrap();
        assert_eq!(set.adapters[idx2].name, "Illumina TruSeq Read 2");
    }

    #[test]
    fn case_insensitive() {
        let set = AdapterSet::new(&[]);
        assert!(set.find(b"acgtagatcggaagagcacacg").is_some());
    }

    #[test]
    fn partial_3p_only_for_trimming() {
        let set = AdapterSet::new(&[]);
        // Read ends with the first 7 bases of TruSeq: no QC hit, but a trim hit.
        let read = b"ACGTTGCAACGTTGCAAGATCGG";
        assert!(set.find(read).is_none());
        let (pos, idx) = set.find_for_trim(read, 5).unwrap();
        assert_eq!(pos, read.len() - 7);
        assert!(set.adapters[idx].name.starts_with("Illumina TruSeq"));
        // Below the minimum overlap: no trim.
        assert!(set.find_for_trim(b"ACGTTGCAACGTTGCAAGAT", 5).is_none());
    }

    #[test]
    fn custom_adapters_are_matched() {
        let set = AdapterSet::new(&[b"ttttccccggggaaaa".to_vec()]);
        let (pos, idx) = set.find(b"ACACACTTTTCCCCGGGGAAAA").unwrap();
        assert_eq!(pos, 6);
        assert_eq!(set.adapters[idx].name, "Custom 1");
    }
}
