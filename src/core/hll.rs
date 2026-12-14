//! Mergeable HyperLogLog sketch over pre-hashed 64-bit values.
//!
//! Uses the improved raw estimator from Ertl, *"New cardinality estimation
//! algorithms for HyperLogLog sketches"* (2017), which is accurate over the
//! whole cardinality range without empirical bias-correction tables.
//! With `P = 14` (16 384 one-byte registers) the relative standard error is
//! 1.04 / √16384 ≈ 0.8 %. Sketches merge by register-wise max, so every worker
//! thread can keep its own and they combine losslessly.

pub const P: u32 = 14;
const M: usize = 1 << P;
const Q: u32 = 64 - P;

#[derive(Clone, Debug)]
pub struct Hll {
    regs: Vec<u8>,
}

impl Default for Hll {
    fn default() -> Self {
        Self::new()
    }
}

impl Hll {
    pub fn new() -> Self {
        Self { regs: vec![0; M] }
    }

    /// Insert an already well-mixed 64-bit hash (e.g. xxh3).
    #[inline]
    pub fn insert_hash(&mut self, h: u64) {
        let idx = (h >> Q) as usize;
        // Rank = position of the first 1-bit in the remaining Q bits (1-based),
        // capped at Q + 1 when they are all zero.
        let w = h << P;
        let rank = if w == 0 { Q + 1 } else { w.leading_zeros() + 1 }.min(Q + 1) as u8;
        if rank > self.regs[idx] {
            self.regs[idx] = rank;
        }
    }

    pub fn merge(&mut self, other: &Hll) {
        for (a, &b) in self.regs.iter_mut().zip(other.regs.iter()) {
            if b > *a {
                *a = b;
            }
        }
    }

    /// Estimated number of distinct inserted values.
    pub fn estimate(&self) -> f64 {
        let m = M as f64;
        let mut c = vec![0u32; (Q + 2) as usize];
        for &r in &self.regs {
            c[r as usize] += 1;
        }
        let mut z = m * tau(1.0 - c[(Q + 1) as usize] as f64 / m);
        for k in (1..=Q as usize).rev() {
            z = 0.5 * (z + c[k] as f64);
        }
        z += m * sigma(c[0] as f64 / m);
        let alpha_inf = 1.0 / (2.0 * std::f64::consts::LN_2);
        alpha_inf * m * m / z
    }
}

fn sigma(mut x: f64) -> f64 {
    if x == 1.0 {
        return f64::INFINITY;
    }
    let mut y = 1.0;
    let mut z = x;
    loop {
        x *= x;
        let z_old = z;
        z += x * y;
        y += y;
        if z == z_old {
            return z;
        }
    }
}

fn tau(mut x: f64) -> f64 {
    if x == 0.0 || x == 1.0 {
        return 0.0;
    }
    let mut y = 1.0;
    let mut z = 1.0 - x;
    loop {
        x = x.sqrt();
        let z_old = z;
        y *= 0.5;
        z -= (1.0 - x).powi(2) * y;
        if z == z_old {
            return z / 3.0;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use xxhash_rust::xxh3::xxh3_64;

    fn est(n: u64) -> f64 {
        let mut h = Hll::new();
        for i in 0..n {
            h.insert_hash(xxh3_64(&i.to_le_bytes()));
        }
        h.estimate()
    }

    #[test]
    fn accurate_across_range() {
        for &n in &[0u64, 1, 10, 1_000, 50_000, 1_000_000] {
            let e = est(n);
            let tol = (n as f64 * 0.03).max(1.5);
            assert!((e - n as f64).abs() <= tol, "n={n} est={e}");
        }
    }

    #[test]
    fn merge_equals_union_and_duplicates_ignored() {
        let mut a = Hll::new();
        let mut b = Hll::new();
        for i in 0..20_000u64 {
            a.insert_hash(xxh3_64(&i.to_le_bytes()));
            b.insert_hash(xxh3_64(&(i + 10_000).to_le_bytes()));
            b.insert_hash(xxh3_64(&(i + 10_000).to_le_bytes()));
        }
        a.merge(&b);
        let e = a.estimate();
        assert!((e - 30_000.0).abs() < 900.0, "{e}");
    }
}
