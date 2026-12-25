//! Chunk-level analysis shared by every front-end.
//!
//! The native engine splits each batch of records into chunks, calls
//! [`Analyzer::process_chunk`] on every chunk in parallel, then feeds the
//! results **in order** to a [`FileAccumulator`]. The browser build calls the
//! same two functions sequentially. Because both paths run exactly this code,
//! the CLI and the WebAssembly build produce identical metrics.

use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};

use xxhash_rust::xxh3::xxh3_64;

use crate::core::accum::ReadStats;
use crate::core::adapters::AdapterSet;
use crate::core::complexity::{ComplexitySampler, Coord};
use crate::core::dedup;
use crate::core::errprof::ErrorProfile;
use crate::core::fastq::RecordRef;
use crate::core::header::{
    append_umi, mate_base_name, parse_illumina, parse_ont_channel, parse_ont_start_time, read_index, IlluminaFields,
};
use crate::core::hll::Hll;
use crate::core::merge::{merge_pair, Mate, Merged};
use crate::core::overlap::{correct_overlap, detect_insert, revcomp_into};
use crate::core::phix::is_phix;
use crate::core::readthrough::ReadThrough;
use crate::core::trim::{
    trim_record_with_hit, TrimResult, STEP_ADAPTER, STEP_OVERLAP, STEP_POLY_G, STEP_POLY_X, STEP_QUALITY,
};
use crate::types::{
    FilterReason, FilterStats, MergeStats, ProcessConfig, TrimStats, UmiConfig, UmiLoc, EXACT_DUP_LIMIT,
    MAX_INSERT_SIZE, MAX_QUAL_VS_LEN_POINTS, OVERREP_SAMPLE,
};

/// Bytes of each read used for duplication / overrepresentation keys.
pub const DUP_KEY_LEN: usize = 50;

/// Per-chunk context decided by the driver.
#[derive(Clone, Copy, Debug)]
pub struct ChunkCtx {
    /// Global index (0-based, in input order) of the chunk's first record.
    pub start_index: u64,
    pub long_read: bool,
    /// Return every duplication fingerprint (exact mode) instead of a sketch.
    pub collect_fps: bool,
    /// Keep a quality-vs-length point for records whose index is a multiple of this.
    pub qvl_stride: u64,
    /// Serialise passing records into `ChunkResult::out`.
    pub write_output: bool,
    /// Library-complexity sampling threshold: keys above it are only counted.
    /// `None` = complexity is not measured (per read in this context).
    pub complexity: Option<u64>,
}

/// Chunk settings taken from a [`FileAccumulator`]'s state.
///
/// Parameters from an *earlier* state of the same accumulator give identical
/// results, so a parallel driver may process the next chunks while earlier
/// ones are still being absorbed: exact fingerprints are folded into the
/// sketch once the accumulator has switched to it, surplus quality-vs-length
/// points are dropped by the current stride, and complexity keys above the
/// current sampling threshold are discarded.
#[derive(Clone, Copy, Debug)]
pub struct CtxParams {
    pub collect_fps: bool,
    pub qvl_stride: u64,
    pub complexity: Option<u64>,
}

impl CtxParams {
    pub fn ctx(&self, start_index: u64, long_read: bool, write_output: bool) -> ChunkCtx {
        ChunkCtx {
            start_index,
            long_read,
            collect_fps: self.collect_fps,
            qvl_stride: self.qvl_stride,
            write_output,
            complexity: self.complexity,
        }
    }
}

/// Multiply-rotate hasher for small integer keys updated once per read.
#[derive(Default, Clone, Copy)]
pub struct FastHasher(u64);

impl Hasher for FastHasher {
    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.write_u64(b as u64);
        }
    }
    #[inline]
    fn write_u32(&mut self, n: u32) {
        self.write_u64(n as u64);
    }
    #[inline]
    fn write_u64(&mut self, n: u64) {
        self.0 = (self.0.rotate_left(5) ^ n).wrapping_mul(0x517c_c1b7_2722_0a95);
    }
}

pub type FastMap<K, V> = HashMap<K, V, BuildHasherDefault<FastHasher>>;

/// Header-derived and sampled data for one chunk.
#[derive(Debug, Default)]
pub struct Extras {
    pub tiles: FastMap<u32, (u64, u64)>,
    /// lane → (reads, phred_sum, bases)
    pub lanes: FastMap<u32, (u64, u64, u64)>,
    pub chastity_failed: u64,
    pub ont_channels: HashMap<u32, u64>,
    /// 5-minute slot (unix_secs / 300) → reads
    pub ont_slots: HashMap<u64, u64>,
    /// (global index, length, mean Phred)
    pub qvl: Vec<(u64, u32, f32)>,
    pub barcodes: HashMap<Vec<u8>, u64>,
    pub barcode_sampled: u64,
    pub overrep: Vec<[u8; DUP_KEY_LEN]>,
    pub fps: Vec<u64>,
    pub hll: Option<Hll>,
    /// Sampled complexity keys with tile coordinates, in input order.
    pub cx: Vec<(u64, Coord)>,
    /// Reads whose complexity key was above the sampling threshold.
    pub cx_skipped: u64,
    /// Input reads matching the PhiX genome.
    pub phix_reads: u64,
}

/// Result of analysing one chunk of single-end records (or one mate).
#[derive(Debug)]
pub struct ChunkResult {
    /// Statistics of the reads that passed (all reads when not processing).
    pub main: ReadStats,
    /// Raw statistics of every input read (only when processing is active).
    pub raw: Option<ReadStats>,
    pub filter: FilterStats,
    pub trim: TrimStats,
    pub trimmed_by_adapter: Vec<u64>,
    pub extras: Extras,
    /// Serialised passing records (uncompressed FASTQ / FASTA).
    pub out: Vec<u8>,
    /// Discarded input records (single-end, `--failed-out`).
    pub failed: Vec<u8>,
    pub input_records: u64,
}

/// Paired-end summary accumulated per chunk (and, merged in order, per run).
#[derive(Debug, Default, Clone)]
pub struct PairAccum {
    pub pairs: u64,
    pub pairs_passed: u64,
    pub overlapping: u64,
    pub insert_hist: Vec<u64>,
    pub name_mismatches: u64,
    /// Chunk level: sampled pair keys and the count of unsampled ones.
    pub cx: Vec<(u64, Coord)>,
    pub cx_skipped: u64,
    /// Run level: pair-key complexity sampler (`None` when disabled).
    pub complexity: Option<Box<ComplexitySampler>>,
    pub optical_distance: Option<u32>,
    pub errors: ErrorProfile,
    /// Pairs merged into one read (`None` without `--merge`).
    pub merged: Option<MergeStats>,
    /// Adapter read-through (`None` when adapter detection is off).
    pub read_through: Option<ReadThrough>,
    /// Reads written as unpaired / as failed.
    pub unpaired_reads: u64,
    pub failed_reads: u64,
}

impl PairAccum {
    /// Chunk-level accumulator for `an`'s settings.
    fn for_chunk(an: &Analyzer) -> Self {
        PairAccum {
            merged: (an.processing && an.cfg.merge).then(MergeStats::default),
            read_through: an.cfg.flags.adapter_detection.then(ReadThrough::default),
            ..Default::default()
        }
    }

    /// Run-level accumulator for `an`'s settings.
    pub fn for_run(an: &Analyzer) -> Self {
        PairAccum {
            complexity: an.cfg.flags.complexity.then(|| Box::new(ComplexitySampler::new())),
            optical_distance: an.cfg.optical_distance,
            ..Self::for_chunk(an)
        }
    }

    /// Sampling threshold for chunk contexts.
    pub fn complexity_threshold(&self) -> Option<u64> {
        self.complexity.as_ref().map(|s| s.threshold())
    }

    /// Merge a chunk. Chunks must be merged in input order.
    pub fn merge(&mut self, o: &PairAccum) {
        self.pairs += o.pairs;
        self.pairs_passed += o.pairs_passed;
        self.overlapping += o.overlapping;
        self.name_mismatches += o.name_mismatches;
        if self.insert_hist.len() < o.insert_hist.len() {
            self.insert_hist.resize(o.insert_hist.len(), 0);
        }
        for (d, s) in self.insert_hist.iter_mut().zip(&o.insert_hist) {
            *d += s;
        }
        if let Some(cx) = self.complexity.as_mut() {
            cx.skip(o.cx_skipped);
            for &(k, c) in &o.cx {
                cx.insert(k, c);
            }
        }
        self.errors.merge(&o.errors);
        if let (Some(d), Some(s)) = (self.merged.as_mut(), &o.merged) {
            d.merge(s);
        }
        if let (Some(d), Some(s)) = (self.read_through.as_mut(), &o.read_through) {
            d.merge(s);
        }
        self.unpaired_reads += o.unpaired_reads;
        self.failed_reads += o.failed_reads;
    }
}

#[derive(Debug)]
pub struct PairChunkResult {
    pub r1: ChunkResult,
    pub r2: ChunkResult,
    pub pair: PairAccum,
    /// Serialised merged reads (`--merge`).
    pub merged: Vec<u8>,
    /// Serialised reads whose mate was discarded (`--unpaired-out`).
    pub unpaired: Vec<u8>,
    /// Discarded input reads (`--failed-out`).
    pub failed: Vec<u8>,
}

/// Immutable, shareable analysis settings.
#[derive(Debug, Clone)]
pub struct Analyzer {
    pub cfg: ProcessConfig,
    pub adapters: AdapterSet,
    pub processing: bool,
}

impl Analyzer {
    pub fn new(cfg: ProcessConfig) -> Self {
        let adapters = AdapterSet::new(&cfg.custom_adapters);
        let processing = cfg.processing_active();
        Self { cfg, adapters, processing }
    }

    pub fn new_chunk(&self, ctx: &ChunkCtx) -> ChunkResult {
        let n = self.adapters.len();
        let flags = &self.cfg.flags;
        ChunkResult {
            main: ReadStats::new(n, flags.kmer_analysis),
            raw: self.processing.then(|| ReadStats::new(n, false)),
            filter: FilterStats::default(),
            trim: TrimStats::default(),
            trimmed_by_adapter: vec![0; n],
            extras: Extras { hll: (flags.duplication_check && !ctx.collect_fps).then(Hll::new), ..Default::default() },
            out: Vec::new(),
            failed: Vec::new(),
            input_records: 0,
        }
    }

    /// Analyse a chunk of single-end records.
    pub fn process_chunk<'a, I>(&self, ctx: ChunkCtx, records: I) -> ChunkResult
    where
        I: IntoIterator<Item = RecordRef<'a>>,
    {
        self.process_chunk_marked(ctx, records.into_iter().map(|r| (r, false)))
    }

    /// Like [`Self::process_chunk`], with a duplicate flag per record from a
    /// [`Deduper`](crate::core::dedup::Deduper) run over the input in order.
    /// A flagged record that would otherwise pass is filtered as a duplicate.
    pub fn process_chunk_marked<'a, I>(&self, ctx: ChunkCtx, records: I) -> ChunkResult
    where
        I: IntoIterator<Item = (RecordRef<'a>, bool)>,
    {
        let mut r = self.new_chunk(&ctx);
        let umi = self.umi();
        let failed_out = self.cfg.failed_out.is_some();
        let mut id_buf = Vec::new();
        for (i, (raw, dup)) in records.into_iter().enumerate() {
            let gidx = ctx.start_index + i as u64;
            let mut rec = raw;
            let mut has_umi = false;
            if let Some(u) = umi {
                let (code, strip) = match u.loc {
                    UmiLoc::Read1 => (&raw.seq[..u.len.min(raw.seq.len())], u.len + u.skip),
                    UmiLoc::Read2 => (&[][..], 0),
                    UmiLoc::Index => (index_of(&raw).unwrap_or_default(), 0),
                };
                if !code.is_empty() {
                    rec = with_umi(raw, strip, code, &u.prefix, &mut id_buf);
                    has_umi = true;
                }
            }
            match self.prepare(&raw, &rec, None, &mut r) {
                TrimResult::Drop(reason) => {
                    r.filter.add(reason);
                    if failed_out {
                        write_failed(&raw, reason, &mut r.failed);
                    }
                }
                TrimResult::Keep { start, end, .. } if dup => {
                    // Still part of the library: counted for complexity.
                    if let Some(th) = ctx.complexity {
                        let key = read_key(&rec.seq[start..end]);
                        let coord = || coord_of(parse_illumina(raw.id).as_ref());
                        sample_key(th, key, coord, &mut r.extras);
                    }
                    r.filter.add(FilterReason::Duplicate);
                    if failed_out {
                        write_failed(&raw, FilterReason::Duplicate, &mut r.failed);
                    }
                }
                keep => {
                    r.trim.umi_extracted += has_umi as u64;
                    // Header fields come from the raw name (a UMI adds a field).
                    let hdr = self.needs_header(&ctx).then(|| parse_illumina(raw.id)).flatten();
                    self.accept(&ctx, gidx, &rec, keep, Known { header: hdr.as_ref(), key: None }, &mut r)
                }
            }
        }
        r
    }

    /// Analyse a chunk of read pairs. A pair is kept only if both mates pass.
    pub fn process_pair_chunk<'a, I>(&self, ctx: ChunkCtx, pairs: I) -> PairChunkResult
    where
        I: IntoIterator<Item = (RecordRef<'a>, RecordRef<'a>)>,
    {
        self.process_pair_chunk_marked(ctx, pairs.into_iter().map(|p| (p, false)))
    }

    /// Like [`Self::process_pair_chunk`], with a duplicate flag per pair.
    ///
    /// Per pair: the UMI is moved into both names (`--umi`), the insert size is
    /// found from the R1/R2 overlap, mismatches inside the overlap are
    /// corrected from the confident mate (`--correction`), then both mates are
    /// trimmed and filtered. Raw statistics always describe the input reads.
    pub fn process_pair_chunk_marked<'a, I>(&self, ctx: ChunkCtx, pairs: I) -> PairChunkResult
    where
        I: IntoIterator<Item = ((RecordRef<'a>, RecordRef<'a>), bool)>,
    {
        let mut r1 = self.new_chunk(&ctx);
        let mut r2 = self.new_chunk(&ctx);
        let mut pair = PairAccum::for_chunk(self);
        let (mut merged_out, mut unpaired_out, mut failed_out) = (Vec::new(), Vec::new(), Vec::new());
        let (write_unpaired, write_failed_reads) = (self.cfg.unpaired_out.is_some(), self.cfg.failed_out.is_some());
        let mut merged = Merged::default();
        // Complexity is measured per pair here, not per mate.
        let cx = ctx.complexity;
        let ctx = ChunkCtx { complexity: None, ..ctx };
        let err_profile = self.cfg.flags.error_profile;
        let mut rc = Vec::new();
        let umi = self.umi();
        let correction = self.processing && self.cfg.correction;
        let (mut id1, mut id2) = (Vec::new(), Vec::new());
        let (mut s1, mut q1, mut s2, mut q2) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for (i, ((a, b), dup)) in pairs.into_iter().enumerate() {
            let gidx = ctx.start_index + i as u64;
            pair.pairs += 1;
            if mate_base_name(a.id) != mate_base_name(b.id) {
                pair.name_mismatches += 1;
            }

            let (mut wa, mut wb) = (a, b);
            let mut has_umi = false;
            let mut cycles = (0, 0);
            if let Some(u) = umi {
                let (code, strip1, strip2) = match u.loc {
                    UmiLoc::Read1 => (&a.seq[..u.len.min(a.seq.len())], u.len + u.skip, 0),
                    UmiLoc::Read2 => (&b.seq[..u.len.min(b.seq.len())], 0, u.len + u.skip),
                    UmiLoc::Index => (index_of(&a).unwrap_or_default(), 0, 0),
                };
                if !code.is_empty() {
                    wa = with_umi(a, strip1, code, &u.prefix, &mut id1);
                    wb = with_umi(b, strip2, code, &u.prefix, &mut id2);
                    has_umi = true;
                    cycles = (strip1.min(a.seq.len()), strip2.min(b.seq.len()));
                }
            }

            revcomp_into(wb.seq, &mut rc);
            let insert = detect_insert(wa.seq, &rc, self.cfg.overlap_min_len, self.cfg.overlap_max_mismatch);
            if let Some(ins) = insert {
                pair.overlapping += 1;
                let bucket = ins.min(MAX_INSERT_SIZE);
                if pair.insert_hist.len() <= bucket {
                    pair.insert_hist.resize(bucket + 1, 0);
                }
                pair.insert_hist[bucket] += 1;
                if let Some(rt) = pair.read_through.as_mut() {
                    // Bases removed from one mate's 5' end follow the insert in the other.
                    rt.add_pair(ins, wa.seq, wb.seq, (cycles.1, cycles.0));
                }
                if let (true, Some(qa), Some(qb)) = (err_profile, wa.qual, wb.qual) {
                    pair.errors.add_pair(ins, (wa.seq, qa, cycles.0), (wb.seq, qb, cycles.1));
                }
            }

            let mut corrected = (0, 0);
            if let (true, Some(ins), Some(qa), Some(qb)) = (correction, insert, wa.qual, wb.qual) {
                for (dst, src) in [(&mut s1, wa.seq), (&mut q1, qa), (&mut s2, wb.seq), (&mut q2, qb)] {
                    dst.clear();
                    dst.extend_from_slice(src);
                }
                corrected = correct_overlap(ins, &mut s1, &mut q1, &mut s2, &mut q2);
                if corrected.0 > 0 {
                    wa = RecordRef { id: wa.id, seq: &s1, qual: Some(&q1) };
                }
                if corrected.1 > 0 {
                    wb = RecordRef { id: wb.id, seq: &s2, qual: Some(&q2) };
                }
            }

            let cut = if self.processing && self.cfg.trim_adapters { insert } else { None };
            let t1 = self.prepare(&a, &wa, cut, &mut r1);
            let t2 = self.prepare(&b, &wb, cut, &mut r2);
            // R1's raw name, parsed once for both mates (same cluster).
            let both_kept = matches!((t1, t2), (TrimResult::Keep { .. }, TrimResult::Keep { .. }));
            let hdr = (both_kept && (cx.is_some() || self.needs_header(&ctx))).then(|| parse_illumina(a.id)).flatten();
            // Mate keys, shared by the pair's complexity key and the per-mate duplication statistics.
            let mut keys = (None, None);
            if let (
                Some(th),
                TrimResult::Keep { start: s1, end: e1, .. },
                TrimResult::Keep { start: s2, end: e2, .. },
            ) = (cx, t1, t2)
            {
                let (k1, k2) = (read_key(&wa.seq[s1..e1]), read_key(&wb.seq[s2..e2]));
                keys = (Some(k1), Some(k2));
                let key = pair_key(k1, k2);
                if key <= th {
                    pair.cx.push((key, coord_of(hdr.as_ref())));
                } else {
                    pair.cx_skipped += 1;
                }
            }
            let phix = TrimResult::Drop(FilterReason::Phix);
            // Why each mate is discarded, if the pair does not pass.
            let mut dropped = None;
            match (t1, t2) {
                _ if t1 == phix || t2 == phix => dropped = Some([FilterReason::Phix; 2]),
                (TrimResult::Keep { .. }, TrimResult::Keep { .. }) if dup => {
                    dropped = Some([FilterReason::Duplicate; 2]);
                }
                (TrimResult::Keep { .. }, TrimResult::Keep { .. }) => {
                    pair.pairs_passed += 1;
                    for (res, n) in [(&mut r1, corrected.0), (&mut r2, corrected.1)] {
                        res.trim.umi_extracted += has_umi as u64;
                        res.trim.bases_corrected += n as u64;
                        res.trim.reads_corrected += (n > 0) as u64;
                    }
                    // A merged pair is written as one read instead of as two.
                    let mut ctx = ctx;
                    if let (Some(stats), Some(ins)) = (pair.merged.as_mut(), insert) {
                        if self.merge(ins, (&wa, t1), (&wb, t2), &mut merged) {
                            stats.add(&merged);
                            if ctx.write_output {
                                write_merged(wa.id, &merged, &mut merged_out);
                                ctx.write_output = false;
                            }
                        }
                    }
                    let h = hdr.as_ref();
                    self.accept(&ctx, gidx, &wa, t1, Known { header: h, key: keys.0 }, &mut r1);
                    self.accept(&ctx, gidx, &wb, t2, Known { header: h, key: keys.1 }, &mut r2);
                }
                _ => {
                    dropped = Some([t1, t2].map(|t| match t {
                        TrimResult::Drop(reason) => reason,
                        TrimResult::Keep { .. } => FilterReason::MateFiltered,
                    }));
                }
            }
            if let Some(reasons) = dropped {
                let mates = [(&a, &wa, t1, &mut r1), (&b, &wb, t2, &mut r2)];
                for ((raw, rec, t, res), reason) in mates.into_iter().zip(reasons) {
                    res.filter.add(reason);
                    match t {
                        // A later copy of a duplicate pair is no new information.
                        TrimResult::Keep { start, end, .. }
                            if write_unpaired && reason == FilterReason::MateFiltered && !dup =>
                        {
                            pair.unpaired_reads += 1;
                            write_record(
                                rec.id,
                                &rec.seq[start..end],
                                rec.qual.map(|q| &q[start..end]),
                                &mut unpaired_out,
                            );
                        }
                        _ if write_failed_reads => {
                            pair.failed_reads += 1;
                            write_failed(raw, reason, &mut failed_out);
                        }
                        _ => {}
                    }
                }
            }
        }
        PairChunkResult { r1, r2, pair, merged: merged_out, unpaired: unpaired_out, failed: failed_out }
    }

    /// Merge a passing pair. `false` when trimming left a gap between the mates
    /// or the merged read would be outside the length limits.
    fn merge(&self, insert: usize, a: (&RecordRef, TrimResult), b: (&RecordRef, TrimResult), out: &mut Merged) -> bool {
        let (TrimResult::Keep { start: s1, end: e1, .. }, TrimResult::Keep { start: s2, end: e2, .. }) = (a.1, b.1)
        else {
            return false;
        };
        let r1 = Mate { seq: a.0.seq, qual: a.0.qual, kept: (s1, e1) };
        let r2 = Mate { seq: b.0.seq, qual: b.0.qual, kept: (s2, e2) };
        merge_pair(insert, r1, r2, out) && {
            let n = out.seq.len() as u64;
            n >= self.cfg.effective_min_length() && self.cfg.max_length.is_none_or(|m| n <= m)
        }
    }

    /// UMI settings, when processing is active.
    #[inline]
    fn umi(&self) -> Option<&UmiConfig> {
        self.cfg.umi.as_ref().filter(|_| self.processing)
    }

    /// Seed for duplicate keys: the header index when it is the UMI (reads
    /// with the same sequence but different UMIs are distinct molecules).
    #[inline]
    fn dedup_seed(&self, rec: &RecordRef) -> u64 {
        match self.umi() {
            Some(u) if u.loc == UmiLoc::Index => index_of(rec).map_or(0, xxh3_64),
            _ => 0,
        }
    }

    /// Duplicate fingerprint of a raw single-end record (`--dedup`).
    #[inline]
    pub fn dedup_key(&self, rec: &RecordRef) -> u64 {
        dedup::read_key(rec.seq, self.dedup_seed(rec))
    }

    /// Duplicate fingerprint of a raw read pair (`--dedup`).
    #[inline]
    pub fn dedup_pair_key(&self, a: &RecordRef, b: &RecordRef) -> u64 {
        dedup::pair_key(a.seq, b.seq, self.dedup_seed(a))
    }

    /// Record raw stats of the input read (when processing) and run the
    /// trimming pipeline on the working copy (after UMI removal / correction).
    #[inline]
    fn prepare(&self, raw: &RecordRef, rec: &RecordRef, overlap_cut: Option<usize>, r: &mut ChunkResult) -> TrimResult {
        r.input_records += 1;
        let phix = self.cfg.flags.phix_screen && is_phix(raw.seq);
        r.extras.phix_reads += phix as u64;
        if !self.processing {
            return TrimResult::Keep { start: 0, end: rec.seq.len(), adapter: None, steps: 0 };
        }
        let mut known = None;
        if let Some(st) = r.raw.as_mut() {
            let hit = if self.cfg.flags.adapter_detection { self.adapters.find(raw.seq) } else { None };
            st.add(raw.seq, raw.qual, hit.map(|(p, i)| (i, p)));
            // The trimmer searches the same bases unless UMI removal or
            // correction produced a different working sequence.
            if self.cfg.flags.adapter_detection && std::ptr::eq(raw.seq, rec.seq) {
                known = Some(hit);
            }
        }
        if phix && self.cfg.remove_phix {
            return TrimResult::Drop(FilterReason::Phix);
        }
        trim_record_with_hit(rec.seq, rec.qual, &self.cfg, &self.adapters, overlap_cut, known)
    }

    /// Whether [`Self::accept`] uses the parsed Illumina header.
    #[inline]
    fn needs_header(&self, ctx: &ChunkCtx) -> bool {
        self.cfg.flags.per_tile_quality || ctx.complexity.is_some()
    }

    /// Account a passing read: main stats, trimming stats, header extras, output.
    #[inline]
    fn accept(&self, ctx: &ChunkCtx, gidx: u64, rec: &RecordRef, t: TrimResult, known: Known, r: &mut ChunkResult) {
        let TrimResult::Keep { start, end, adapter, steps } = t else { return };
        let Known { header: hdr, key } = known;
        let flags = &self.cfg.flags;
        let seq = &rec.seq[start..end];
        let qual = rec.qual.map(|q| &q[start..end]);
        // With adapter trimming the kept bases lie inside the region the trimmer
        // searched and end before any seed it found, so they hold no seed.
        let searched = self.processing && self.cfg.trim_adapters;
        let hit = if flags.adapter_detection && !searched { self.adapters.find(seq) } else { None };
        let summary = r.main.add(seq, qual, hit.map(|(p, i)| (i, p)));

        if self.processing {
            let removed = (rec.seq.len() - seq.len()) as u64;
            if removed > 0 {
                r.trim.reads_trimmed += 1;
                r.trim.bases_removed += removed;
            }
            if steps & STEP_ADAPTER != 0 {
                r.trim.adapter_trimmed += 1;
                if let Some((idx, pos)) = adapter {
                    r.trim.adapter_bases_removed += (rec.seq.len() - pos) as u64;
                    r.trimmed_by_adapter[idx] += 1;
                }
            }
            if steps & STEP_POLY_G != 0 {
                r.trim.poly_g_trimmed += 1;
            }
            if steps & STEP_POLY_X != 0 {
                r.trim.poly_x_trimmed += 1;
            }
            if steps & STEP_QUALITY != 0 {
                r.trim.quality_trimmed += 1;
            }
            if steps & STEP_OVERLAP != 0 {
                r.trim.overlap_trimmed += 1;
            }
        }

        let ex = &mut r.extras;
        let sampled = gidx < OVERREP_SAMPLE as u64;
        if flags.per_tile_quality {
            if let Some(f) = hdr {
                let t = ex.tiles.entry(f.tile).or_insert((0, 0));
                t.0 += summary.qual_sum;
                t.1 += summary.qual_len as u64;
                let l = ex.lanes.entry(f.lane).or_insert((0, 0, 0));
                l.0 += 1;
                l.1 += summary.qual_sum;
                l.2 += summary.qual_len as u64;
                if f.filtered == Some(true) {
                    ex.chastity_failed += 1;
                }
                if sampled {
                    if let Some(ix) = f.index {
                        ex.barcode_sampled += 1;
                        match ex.barcodes.get_mut(ix) {
                            Some(c) => *c += 1,
                            None => {
                                ex.barcodes.insert(ix.to_vec(), 1);
                            }
                        }
                    }
                }
            }
        }
        if ctx.long_read {
            if let Some(ch) = parse_ont_channel(rec.id) {
                *ex.ont_channels.entry(ch).or_insert(0) += 1;
            }
            if let Some(ts) = parse_ont_start_time(rec.id) {
                *ex.ont_slots.entry(ts / 300).or_insert(0) += 1;
            }
        }
        if ctx.long_read && gidx.is_multiple_of(ctx.qvl_stride.max(1)) {
            if let Some(mq) = summary.mean_quality() {
                ex.qvl.push((gidx, seq.len() as u32, mq));
            }
        }
        let key_len = seq.len().min(DUP_KEY_LEN);
        if flags.overrep_sequences && sampled && key_len > 0 {
            let mut key = [0u8; DUP_KEY_LEN];
            key[..key_len].copy_from_slice(&seq[..key_len]);
            ex.overrep.push(key);
        }
        if flags.duplication_check || ctx.complexity.is_some() {
            let fp = key.unwrap_or_else(|| read_key(seq));
            if flags.duplication_check {
                match ex.hll.as_mut() {
                    Some(h) => h.insert_hash(fp),
                    None => ex.fps.push(fp),
                }
            }
            if let Some(th) = ctx.complexity {
                sample_key(th, fp, || coord_of(hdr), ex);
            }
        }

        if ctx.write_output {
            write_record(rec.id, seq, qual, &mut r.out);
        }
    }
}

/// Append a record as FASTQ, or as FASTA when it has no qualities.
#[inline]
fn write_record(id: &[u8], seq: &[u8], qual: Option<&[u8]>, out: &mut Vec<u8>) {
    write_named(&[id], seq, qual, out)
}

/// [`write_record`] with the name given in parts.
#[inline]
fn write_named(id: &[&[u8]], seq: &[u8], qual: Option<&[u8]>, out: &mut Vec<u8>) {
    out.push(if qual.is_some() { b'@' } else { b'>' });
    for part in id {
        out.extend_from_slice(part);
    }
    out.push(b'\n');
    out.extend_from_slice(seq);
    if let Some(q) = qual {
        out.extend_from_slice(b"\n+\n");
        out.extend_from_slice(q);
    }
    out.push(b'\n');
}

/// Append a discarded input record, with the reason added to its name.
fn write_failed(raw: &RecordRef, reason: FilterReason, out: &mut Vec<u8>) {
    write_named(&[raw.id, b" filter=", reason.key().as_bytes()], raw.seq, raw.qual, out)
}

/// Append a merged read, named after R1 without its `/1` mate suffix.
fn write_merged(r1_id: &[u8], m: &Merged, out: &mut Vec<u8>) {
    let name = mate_base_name(r1_id);
    let end = r1_id.iter().position(|b| b.is_ascii_whitespace()).unwrap_or(r1_id.len());
    write_named(&[name, &r1_id[end..]], &m.seq, (!m.qual.is_empty()).then_some(&m.qual), out)
}

/// Index sequence from an Illumina header (`1:N:0:ACGTACGT`, `#ACGT/1`).
#[inline]
fn index_of<'a>(rec: &RecordRef<'a>) -> Option<&'a [u8]> {
    read_index(rec.id)
}

/// The record with `umi` appended to its name and its first `strip` bases removed.
#[inline]
fn with_umi<'b>(rec: RecordRef<'b>, strip: usize, umi: &[u8], prefix: &str, id_buf: &'b mut Vec<u8>) -> RecordRef<'b> {
    append_umi(rec.id, prefix, umi, id_buf);
    let s = strip.min(rec.seq.len());
    RecordRef { id: id_buf, seq: &rec.seq[s..], qual: rec.qual.map(|q| &q[s..]) }
}

/// What the caller of [`Analyzer::accept`] already computed for the read.
#[derive(Clone, Copy)]
struct Known<'h, 'n> {
    /// The read's parsed Illumina name, when [`Analyzer::needs_header`].
    header: Option<&'h IlluminaFields<'n>>,
    /// Its duplication key ([`read_key`] of the kept bases).
    key: Option<u64>,
}

/// Complexity key of a (trimmed) read: its first [`DUP_KEY_LEN`] bases, the
/// same key as the duplication statistics.
#[inline]
fn read_key(seq: &[u8]) -> u64 {
    xxh3_64(&seq[..seq.len().min(DUP_KEY_LEN)])
}

/// Complexity key of a pair from its mates' keys (ordered: R1/R2 swapped is
/// another molecule), mixed so that every bit of the result is uniform.
#[inline]
fn pair_key(k1: u64, k2: u64) -> u64 {
    // moremur finaliser of an asymmetric combination.
    let mut x = k1 ^ k2.rotate_left(32).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    x ^= x >> 27;
    x = x.wrapping_mul(0x3c79_ac49_2ba7_b653);
    x ^= x >> 33;
    x = x.wrapping_mul(0x1c69_b3f7_4ac4_ae35);
    x ^ (x >> 27)
}

/// Tile coordinates of a read, if its name is an Illumina name.
#[inline]
fn coord_of(hdr: Option<&IlluminaFields>) -> Coord {
    hdr.map_or(Coord::NONE, |f| Coord::new(f.lane, f.tile, f.x, f.y))
}

#[inline]
fn sample_key(threshold: u64, key: u64, coord: impl FnOnce() -> Coord, ex: &mut Extras) {
    if key <= threshold {
        ex.cx.push((key, coord()));
    } else {
        ex.cx_skipped += 1;
    }
}

// ---------------------------------------------------------------------------
// File-level accumulation
// ---------------------------------------------------------------------------

/// Identity hasher for already-hashed u64 fingerprints.
#[derive(Default)]
pub struct IdentityHasher(u64);

impl Hasher for IdentityHasher {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = (self.0 << 8) | b as u64;
        }
    }
    fn write_u64(&mut self, n: u64) {
        self.0 = n;
    }
}

pub type FingerprintSet = HashSet<u64, BuildHasherDefault<IdentityHasher>>;

/// Totals for one file (or one mate), built by absorbing chunk results in order.
#[derive(Debug)]
pub struct FileAccumulator {
    pub main: ReadStats,
    pub raw: Option<ReadStats>,
    pub filter: FilterStats,
    pub trim: TrimStats,
    pub trimmed_by_adapter: Vec<u64>,
    pub tiles: HashMap<u32, (u64, u64)>,
    pub lanes: HashMap<u32, (u64, u64, u64)>,
    pub chastity_failed: u64,
    pub ont_channels: HashMap<u32, u64>,
    pub ont_slots: HashMap<u64, u64>,
    pub qvl: Vec<(u64, u32, f32)>,
    pub qvl_stride: u64,
    pub barcodes: HashMap<Vec<u8>, u64>,
    pub barcode_sampled: u64,
    pub overrep: HashMap<[u8; DUP_KEY_LEN], u64>,
    pub overrep_sampled: u64,
    pub exact_fps: Option<FingerprintSet>,
    pub hll: Hll,
    pub dup_sample: HashMap<u64, u32, BuildHasherDefault<IdentityHasher>>,
    pub dup_sample_count: u64,
    /// Read-level complexity sampler (single-end; `None` in paired-end mode,
    /// where pairs are sampled instead).
    pub complexity: Option<ComplexitySampler>,
    pub optical_distance: Option<u32>,
    pub phix_screen: bool,
    pub phix_reads: u64,
    pub input_records: u64,
    pub malformed: u64,
}

impl FileAccumulator {
    pub fn new(an: &Analyzer) -> Self {
        let n = an.adapters.len();
        Self {
            main: ReadStats::new(n, an.cfg.flags.kmer_analysis),
            raw: an.processing.then(|| ReadStats::new(n, false)),
            filter: FilterStats::default(),
            trim: TrimStats::default(),
            trimmed_by_adapter: vec![0; n],
            tiles: HashMap::new(),
            lanes: HashMap::new(),
            chastity_failed: 0,
            ont_channels: HashMap::new(),
            ont_slots: HashMap::new(),
            qvl: Vec::new(),
            qvl_stride: 1,
            barcodes: HashMap::new(),
            barcode_sampled: 0,
            overrep: HashMap::new(),
            overrep_sampled: 0,
            exact_fps: an.cfg.flags.duplication_check.then(FingerprintSet::default),
            hll: Hll::new(),
            dup_sample: HashMap::default(),
            dup_sample_count: 0,
            complexity: an.cfg.flags.complexity.then(ComplexitySampler::new),
            optical_distance: an.cfg.optical_distance,
            phix_screen: an.cfg.flags.phix_screen,
            phix_reads: 0,
            input_records: 0,
            malformed: 0,
        }
    }

    /// Context for a chunk starting at `start_index`.
    pub fn ctx(&self, start_index: u64, long_read: bool, write_output: bool) -> ChunkCtx {
        self.params().ctx(start_index, long_read, write_output)
    }

    /// The state-dependent part of chunk contexts.
    pub fn params(&self) -> CtxParams {
        CtxParams {
            collect_fps: self.exact_fps.is_some(),
            qvl_stride: self.qvl_stride,
            complexity: self.complexity.as_ref().map(|s| s.threshold()),
        }
    }

    /// Merge a chunk result. Chunks must be absorbed in input order.
    /// Returns the chunk's serialised output.
    pub fn absorb(&mut self, mut r: ChunkResult) -> Vec<u8> {
        self.main.merge(&r.main);
        if let (Some(dst), Some(src)) = (self.raw.as_mut(), r.raw.as_ref()) {
            dst.merge(src);
        }
        self.filter.merge(&r.filter);
        self.trim.merge(&r.trim);
        for (d, s) in self.trimmed_by_adapter.iter_mut().zip(&r.trimmed_by_adapter) {
            *d += s;
        }
        self.input_records += r.input_records;
        let ex = std::mem::take(&mut r.extras);
        for (k, v) in ex.tiles {
            let e = self.tiles.entry(k).or_insert((0, 0));
            e.0 += v.0;
            e.1 += v.1;
        }
        for (k, v) in ex.lanes {
            let e = self.lanes.entry(k).or_insert((0, 0, 0));
            e.0 += v.0;
            e.1 += v.1;
            e.2 += v.2;
        }
        self.chastity_failed += ex.chastity_failed;
        self.phix_reads += ex.phix_reads;
        if let Some(cx) = self.complexity.as_mut() {
            cx.skip(ex.cx_skipped);
            for (k, c) in ex.cx {
                cx.insert(k, c);
            }
        }
        for (k, v) in ex.ont_channels {
            *self.ont_channels.entry(k).or_insert(0) += v;
        }
        for (k, v) in ex.ont_slots {
            *self.ont_slots.entry(k).or_insert(0) += v;
        }
        let stride = self.qvl_stride;
        self.qvl.extend(ex.qvl.into_iter().filter(|p| p.0 % stride == 0));
        while self.qvl.len() > 2 * MAX_QUAL_VS_LEN_POINTS {
            self.qvl_stride *= 2;
            let s = self.qvl_stride;
            self.qvl.retain(|p| p.0 % s == 0);
        }
        for (k, v) in ex.barcodes {
            *self.barcodes.entry(k).or_insert(0) += v;
        }
        self.barcode_sampled += ex.barcode_sampled;
        for key in ex.overrep {
            if self.overrep_sampled >= OVERREP_SAMPLE as u64 {
                break;
            }
            *self.overrep.entry(key).or_insert(0) += 1;
            self.overrep_sampled += 1;
        }
        if let Some(h) = ex.hll {
            self.hll.merge(&h);
        }
        for fp in ex.fps {
            if self.dup_sample_count < OVERREP_SAMPLE as u64 {
                *self.dup_sample.entry(fp).or_insert(0) += 1;
                self.dup_sample_count += 1;
            }
            match self.exact_fps.as_mut() {
                Some(set) => {
                    set.insert(fp);
                }
                None => self.hll.insert_hash(fp),
            }
        }
        if self.exact_fps.as_ref().is_some_and(|s| s.len() > EXACT_DUP_LIMIT) {
            // Too many distinct sequences for exact tracking: switch to the sketch.
            for &fp in self.exact_fps.as_ref().unwrap() {
                self.hll.insert_hash(fp);
            }
            self.exact_fps = None;
        }
        std::mem::take(&mut r.out)
    }

    /// Number of distinct fingerprints and the method used.
    pub fn distinct(&self) -> (u64, &'static str) {
        match &self.exact_fps {
            Some(s) => (s.len() as u64, "exact"),
            None => (self.hll.estimate().round() as u64, "hyperloglog"),
        }
    }
}
