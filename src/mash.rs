//! Mash-style k-mer-size correction and the chance-collision noise floor
//! (a port of ploidyspec/mash.py; same formulas, same libm, same results).

pub const RESOLUTION_Z_THRESHOLD: f64 = 5.0;

/// Python's max(a, b): the first argument unless the second is greater
/// (so max(-0.0, 0.0) is -0.0, as in Python).
pub fn py_max(a: f64, b: f64) -> f64 {
    if b > a {
        b
    } else {
        a
    }
}

/// Python's min(a, b): the first argument unless the second is smaller.
pub fn py_min(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

/// Mash distance from canonical-k-mer Jaccard; None if jaccard <= 0.
pub fn jaccard_to_distance(jaccard: f64, k: usize) -> Option<f64> {
    if jaccard <= 0.0 {
        return None;
    }
    if jaccard >= 1.0 {
        return Some(0.0);
    }
    Some(-1.0 / k as f64 * (2.0 * jaccard / (1.0 + jaccard)).ln())
}

/// Divergence from the containment index; None if containment <= 0.
pub fn containment_to_p(containment: f64, k: usize) -> Option<f64> {
    if containment <= 0.0 {
        return None;
    }
    if containment >= 1.0 {
        return Some(0.0);
    }
    Some(1.0 - containment.powf(1.0 / k as f64))
}

/// Expected k-mers shared by chance between unrelated sequences with n1, n2
/// distinct canonical k-mers. As Python: the exact integer product, then one
/// rounding to float, divided by 4**k / 2.
pub fn expected_chance_shared(n1: u64, n2: u64, k: usize) -> f64 {
    let space = 4.0f64.powi(k as i32) / 2.0;
    (n1 as u128 * n2 as u128) as f64 / space
}

/// z of the shared count above the chance floor; None if the floor is 0.
pub fn resolution_z(shared: u64, n1: u64, n2: u64, k: usize) -> Option<f64> {
    let expected = expected_chance_shared(n1, n2, k);
    if expected <= 0.0 {
        return None;
    }
    Some((shared as f64 - expected) / expected.sqrt())
}

#[derive(Clone, Debug)]
pub struct PerK {
    pub shared: u64,
    pub n1: u64,
    pub n2: u64,
    pub jaccard: f64,
    pub containment: f64,
    pub distance: Option<f64>,
    pub containment_p: Option<f64>,
    pub z: Option<f64>,
    pub resolution_limited: bool,
}

#[derive(Clone, Debug)]
pub struct Summary {
    pub chosen_k: Option<usize>,
    pub distance: Option<f64>,
    pub containment_p: Option<f64>,
    pub resolution_limited: bool,
    pub k_consistency_spread: Option<f64>,
    /// in the order of the k values given
    pub per_k: Vec<(usize, PerK)>,
}

impl Summary {
    pub fn at(&self, k: usize) -> &PerK {
        &self.per_k.iter().find(|(kk, _)| *kk == k).expect("k in the sweep").1
    }
}

/// summarize_pair_across_k: the distance from the largest k that clears the
/// noise floor; unresolved when none does. stats: (k, shared, n1, n2) per k.
pub fn summarize_pair_across_k(stats: &[(usize, u64, u64, u64)]) -> Summary {
    let mut per_k = Vec::new();
    let mut valid: Vec<(usize, f64)> = Vec::new();
    for &(k, shared, n1, n2) in stats {
        let union = n1 + n2 - shared;
        let jaccard = if union > 0 { shared as f64 / union as f64 } else { 0.0 };
        let min_n = n1.min(n2);
        let containment = if min_n > 0 { shared as f64 / min_n as f64 } else { 0.0 };
        let z = resolution_z(shared, n1, n2, k);
        let limited = z.is_none_or(|z| z < RESOLUTION_Z_THRESHOLD);
        let distance = jaccard_to_distance(jaccard, k);
        let containment_p = containment_to_p(containment, k);
        if !limited {
            if let Some(d) = distance {
                valid.push((k, d));
            }
        }
        per_k.push((k, PerK { shared, n1, n2, jaccard, containment, distance, containment_p, z, resolution_limited: limited }));
    }
    if valid.is_empty() {
        return Summary {
            chosen_k: None,
            distance: None,
            containment_p: None,
            resolution_limited: true,
            k_consistency_spread: None,
            per_k,
        };
    }
    let (chosen_k, raw) = *valid.iter().max_by_key(|(k, _)| *k).unwrap();
    let spread = if valid.len() > 1 {
        let dmax = valid.iter().map(|v| v.1).fold(f64::NEG_INFINITY, py_max_first);
        let dmin = valid.iter().map(|v| v.1).fold(f64::INFINITY, py_min_first);
        dmax - dmin
    } else {
        0.0
    };
    let cp = per_k.iter().find(|(k, _)| *k == chosen_k).unwrap().1.containment_p;
    Summary {
        chosen_k: Some(chosen_k),
        distance: Some(py_min(py_max(raw, 0.0), 1.0)),
        containment_p: cp,
        resolution_limited: false,
        k_consistency_spread: Some(spread),
        per_k,
    }
}

// Python's max()/min() over an iterable keep the first of equal values.
fn py_max_first(acc: f64, x: f64) -> f64 {
    if x > acc {
        x
    } else {
        acc
    }
}
fn py_min_first(acc: f64, x: f64) -> f64 {
    if x < acc {
        x
    } else {
        acc
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mash_formulas() {
        assert_eq!(jaccard_to_distance(1.0, 21), Some(0.0));
        assert_eq!(jaccard_to_distance(0.0, 21), None);
        let d = jaccard_to_distance(0.5, 21).unwrap();
        assert!((d - (-1.0 / 21.0 * (2.0 * 0.5f64 / 1.5).ln())).abs() < 1e-15);
        assert_eq!(py_max(-0.0, 0.0).to_bits(), (-0.0f64).to_bits());
    }

    #[test]
    fn picks_largest_resolved_k() {
        // 1e6 k-mers each: at k=11 the chance floor (n1 n2 / 2^21) swamps 1,000 shared
        let s = summarize_pair_across_k(&[(11, 1_000, 1_000_000, 1_000_000), (23, 900_000, 1_000_000, 1_000_000)]);
        assert_eq!(s.chosen_k, Some(23));
        assert!(s.at(11).resolution_limited);
        assert!(!s.resolution_limited);
    }
}
