use crate::reference::BitSet574;
use std::sync::OnceLock;

/// Precomputed lgamma(n + 1) = ln(n!) for n = 0..=1024.
fn lfact_table() -> &'static [f64] {
    static TABLE: OnceLock<Vec<f64>> = OnceLock::new();
    TABLE.get_or_init(|| {
        let mut v = vec![0.0f64; 1025];
        for i in 1..v.len() {
            v[i] = v[i - 1] + (i as f64).ln();
        }
        v
    })
}

#[inline]
fn lchoose(m: u32, n: u32) -> f64 {
    let t = lfact_table();
    t[m as usize] - t[n as usize] - t[(m - n) as usize]
}

/// Exact port of `Multifish.quk` in `Model9.R`.
///
/// Arguments match `LabFish` 2-class contingency table columns:
/// - `n00`: class 0 (outside subtype) hits (`== 1`)
/// - `n10`: class 1 (inside subtype) hits (`== 1`)
/// - `n01`: class 0 (outside subtype) misses (`== 0`)
/// - `n11`: class 1 (inside subtype) misses (`== 0`)
pub fn fisher_2x2(mut n00: u32, mut n10: u32, mut n01: u32, mut n11: u32) -> f64 {
    if n00 < n11 {
        std::mem::swap(&mut n00, &mut n11);
        std::mem::swap(&mut n10, &mut n01);
    }
    let n = n00 + n10 + n01 + n11;
    if n == 0 {
        return 1.0;
    }
    let n1 = n10 + n11;
    let n2 = n01 + n11;
    let nmin = n1.min(n2);
    let ttarg = lchoose(n, n10) + lchoose(n - n10, n01) + lchoose(n - n10 - n01, n11);
    let matchval = lchoose(n, n1) + lchoose(n, n2);

    let mut tsub = 0.0f64;
    for m11 in 0..=nmin {
        let m10 = n1 - m11;
        let m01 = n2 - m11;
        if m10 + m01 + m11 > n {
            continue;
        }
        let ttst = lchoose(n, m10) + lchoose(n - m10, m01) + lchoose(n - m10 - m01, m11);
        if ttst - ttarg < 1e-8 {
            tsub += (ttst - matchval).exp();
        }
    }
    tsub
}

#[derive(Debug, Clone, Copy)]
pub struct FishRow {
    pub hit0: u32,
    pub hit1: u32,
    pub miss0: u32,
    pub miss1: u32,
    pub prev0: f64,
    pub prev1: f64,
    pub pval: f64,
}

impl FishRow {
    /// Exact port of `comboval` in `Model9.R` (scale = 1.0).
    pub fn comboval(&self) -> f64 {
        let x1 = if self.hit0 == 0 { 0.25 } else { self.hit0 as f64 };
        let x2 = if self.hit1 == 0 { 0.25 } else { self.hit1 as f64 };
        let x3 = if self.miss0 == 0 { 0.25 } else { self.miss0 as f64 };
        let x4 = if self.miss1 == 0 { 0.25 } else { self.miss1 as f64 };
        let out = (x1 * x4 / (x2 * x3)).ln();
        let adj = (1.0 / x1 + 1.0 / x2 + 1.0 / x3 + 1.0 / x4).sqrt();
        if out < 0.0 {
            (out + adj).min(0.0)
        } else if out > 0.0 {
            (out - adj).max(0.0)
        } else {
            0.0
        }
    }
}

/// Exact port of `LabFish` on a binary bitset feature row over `subset_mask` and `lab1_mask`
/// (where `lab1_mask` is the subset of samples with `lab == TRUE`, and `lab0_mask` is `subset & !lab`).
#[inline]
pub fn lab_fish_row(
    row_ones: &BitSet574,
    row_na: &BitSet574,
    lab0_mask: &BitSet574,
    lab1_mask: &BitSet574,
) -> FishRow {
    let valid0 = lab0_mask.and_not(row_na);
    let valid1 = lab1_mask.and_not(row_na);
    let hit0 = row_ones.count_and(&valid0);
    let hit1 = row_ones.count_and(&valid1);
    let miss0 = valid0.count_ones() - hit0;
    let miss1 = valid1.count_ones() - hit1;
    let tot0 = hit0 + miss0;
    let tot1 = hit1 + miss1;
    let prev0 = if tot0 > 0 {
        hit0 as f64 / tot0 as f64
    } else {
        f64::NAN
    };
    let prev1 = if tot1 > 0 {
        hit1 as f64 / tot1 as f64
    } else {
        f64::NAN
    };
    // Match LabFish fallback when one class has 0 samples in subset:
    let pval = if lab0_mask.count_ones() == 0 || lab1_mask.count_ones() == 0 {
        1.0
    } else {
        fisher_2x2(hit0, hit1, miss0, miss1)
    };
    FishRow {
        hit0,
        hit1,
        miss0,
        miss1,
        prev0,
        prev1,
        pval,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fisher_matches_r() {
        // IRF4 TRUNC in MCD: hit0=4, hit1=3, miss0=496, miss1=71 -> p ~= 0.049084
        let p = fisher_2x2(4, 3, 496, 71);
        assert!((p - 0.049084).abs() < 1e-5, "got {}", p);
    }
}
