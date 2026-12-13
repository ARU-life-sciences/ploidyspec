//! Python's and numpy's numerics, reproduced bit for bit where ploidyspec's
//! outputs depend on them (checked against Python 3.12 / numpy 2.2 by the test
//! vectors in tests/data/pynum_vectors.tsv):
//! - statistics.mean / pstdev: exact rational arithmetic, rounded once (pstdev's
//!   square root correctly rounded, as since Python 3.11);
//! - statistics.median;
//! - builtin sum() over floats (Neumaier-compensated since 3.12) and ints;
//! - numpy's add.reduce (pairwise summation from the identity), mean, median;
//! - format(x, '.Ng');
//! - random.Random: MT19937 seeded from an int, random(), shuffle().

use num_bigint::{BigInt, BigUint, Sign};
use num_traits::{One, ToPrimitive, Zero};

// ---------- exact rationals ----------

/// x = m * 2^e exactly (m signed, 53 bits at most).
fn decompose(x: f64) -> (i64, i32) {
    if x == 0.0 {
        return (0, 0);
    }
    let bits = x.to_bits();
    let neg = bits >> 63 == 1;
    let exp = ((bits >> 52) & 0x7ff) as i32;
    let frac = bits & ((1u64 << 52) - 1);
    let (m, e) = if exp == 0 { (frac, -1074) } else { (frac | (1u64 << 52), exp - 1075) };
    (if neg { -(m as i64) } else { m as i64 }, e)
}

/// x * 2^e (ldexp) for results in the normal range, exactly.
fn ldexp(x: f64, e: i64) -> f64 {
    let mut x = x;
    let mut e = e;
    while e > 1000 {
        x *= f64::from_bits((1023u64 + 1000) << 52);
        e -= 1000;
    }
    while e < -1000 {
        x *= f64::from_bits((1023u64 - 1000) << 52);
        e += 1000;
    }
    x * f64::from_bits(((1023 + e) as u64) << 52)
}

/// a / b correctly rounded to nearest-even (CPython's long_true_divide), b > 0.
pub fn int_true_divide(a: &BigInt, b: &BigUint) -> f64 {
    if a.is_zero() {
        return 0.0;
    }
    let neg = a.sign() == Sign::Minus;
    let a = a.magnitude();
    const MANT: i64 = 53;
    const MIN_EXP: i64 = -1021;
    let diff = a.bits() as i64 - b.bits() as i64;
    let shift = diff.max(MIN_EXP) - MANT - 2;
    let mut inexact = false;
    let x: BigUint = if shift <= 0 {
        a << ((-shift) as u64)
    } else {
        let s = shift as u64;
        let mask = (BigUint::one() << s) - 1u32;
        inexact |= !(a & &mask).is_zero();
        a >> s
    };
    let (q, r) = (&x / b, &x % b);
    inexact |= !r.is_zero();
    let x_size = q.bits() as i64;
    let extra = x_size.max(MIN_EXP - shift) - MANT;
    let mut q = q;
    if extra > 0 {
        let mask = 1u64 << (extra - 1);
        let low = q.iter_u64_digits().next().unwrap_or(0) | inexact as u64;
        if low & mask != 0 && low & (3 * mask - 1) != 0 {
            q += mask;
        }
        q = (q >> (extra as u64)) << (extra as u64);
    }
    let dx = q.to_f64().unwrap();
    let r = ldexp(dx, shift);
    if neg {
        -r
    } else {
        r
    }
}

/// An exact sum of floats: num * 2^exp.
struct ExactSum {
    terms: Vec<(i64, i32)>,
}

impl ExactSum {
    fn of(xs: impl IntoIterator<Item = f64>) -> ExactSum {
        ExactSum { terms: xs.into_iter().map(decompose).collect() }
    }
    /// (numerator, exponent): sum = numerator * 2^exponent
    fn value(&self) -> (BigInt, i32) {
        let emin = self.terms.iter().filter(|t| t.0 != 0).map(|t| t.1).min().unwrap_or(0);
        let mut s = BigInt::zero();
        for &(m, e) in &self.terms {
            if m != 0 {
                s += BigInt::from(m) << ((e - emin) as u64);
            }
        }
        (s, emin)
    }
}

/// num * 2^exp / den as a fraction with an integer denominator.
fn scaled_fraction(num: BigInt, exp: i32, den: BigUint) -> (BigInt, BigUint) {
    if exp >= 0 {
        (num << (exp as u64), den)
    } else {
        (num, den << ((-exp) as u64))
    }
}

/// statistics.mean of floats.
pub fn mean(xs: &[f64]) -> f64 {
    assert!(!xs.is_empty(), "mean requires at least one data point");
    let (s, e) = ExactSum::of(xs.iter().copied()).value();
    let (n, d) = scaled_fraction(s, e, BigUint::from(xs.len()));
    int_true_divide(&n, &d)
}

/// statistics.mean of ints: an int when exact, else the correctly rounded float
/// (returned as f64 either way; exact for integers below 2^53).
pub fn mean_int(xs: &[i64]) -> f64 {
    assert!(!xs.is_empty(), "mean requires at least one data point");
    let s: BigInt = xs.iter().map(|&x| BigInt::from(x)).sum();
    int_true_divide(&s, &BigUint::from(xs.len()))
}

/// statistics.pstdev of floats (3.12: exact sum of squares, correctly rounded sqrt).
pub fn pstdev(xs: &[f64]) -> f64 {
    assert!(!xs.is_empty(), "pstdev requires at least one data point");
    // as fractions over the common denominator 2^-emin: x_i = m_i * 2^(e_i - emin) * 2^emin
    let n = xs.len();
    let terms: Vec<(i64, i32)> = xs.iter().map(|&x| decompose(x)).collect();
    let emin = terms.iter().filter(|t| t.0 != 0).map(|t| t.1).min().unwrap_or(0);
    let ints: Vec<BigInt> = terms
        .iter()
        .map(|&(m, e)| if m == 0 { BigInt::zero() } else { BigInt::from(m) << ((e - emin) as u64) })
        .collect();
    let sx: BigInt = ints.iter().sum();
    let sxx: BigInt = ints.iter().map(|v| v * v).sum();
    // ssd = (n*sxx - sx^2) / n, in units of 2^(2 emin); mss = ssd / n
    let num = BigInt::from(n) * sxx - &sx * &sx; // >= 0
    let num = num.magnitude().clone();
    let den = BigUint::from(n) * BigUint::from(n);
    // value = num / den * 2^(2 emin)
    let (num, den) = if emin >= 0 { (num << (2 * emin) as u64, den) } else { (num, den << (-2 * emin) as u64) };
    float_sqrt_of_frac(&num, &den)
}

/// sqrt(n / m) correctly rounded (statistics._float_sqrt_of_frac).
fn float_sqrt_of_frac(n: &BigUint, m: &BigUint) -> f64 {
    if n.is_zero() {
        return 0.0;
    }
    const WIDTH: i64 = 2 * 53 + 3;
    let q = (n.bits() as i64 - m.bits() as i64 - WIDTH).div_euclid(2);
    let rto = |n: &BigUint, m: &BigUint| -> BigUint {
        let a = (n / m).sqrt();
        let exact = &a * &a * m == *n;
        if exact {
            a
        } else {
            a | BigUint::one()
        }
    };
    let (num, den) = if q >= 0 {
        (rto(n, &(m << (2 * q) as u64)) << q as u64, BigUint::one())
    } else {
        (rto(&(n << (-2 * q) as u64), m), BigUint::one() << (-q) as u64)
    };
    int_true_divide(&BigInt::from(num), &den)
}

/// statistics.median.
pub fn median(xs: &[f64]) -> f64 {
    let mut v = xs.to_vec();
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    assert!(n > 0, "no median for empty data");
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

// ---------- builtin sum() ----------

#[derive(Clone, Copy, Debug)]
pub enum PyNum {
    Int(i64),
    Float(f64),
}

/// sum(items) from the int 0, as CPython 3.12: ints exactly, then on the first
/// float one rounding to float and Neumaier-compensated float addition.
pub fn py_sum(items: &[PyNum]) -> PyNum {
    let mut i_result: i64 = 0;
    let mut it = items.iter();
    let mut f_result;
    loop {
        match it.next() {
            None => return PyNum::Int(i_result),
            Some(PyNum::Int(v)) => i_result += v,
            Some(PyNum::Float(x)) => {
                f_result = i_result as f64 + x;
                break;
            }
        }
    }
    let mut c = 0.0f64;
    for item in it {
        match *item {
            PyNum::Float(x) => {
                let t = f_result + x;
                if f_result.abs() >= x.abs() {
                    c += (f_result - t) + x;
                } else {
                    c += (x - t) + f_result;
                }
                f_result = t;
            }
            PyNum::Int(v) => f_result += v as f64,
        }
    }
    if c != 0.0 && c.is_finite() {
        f_result += c;
    }
    PyNum::Float(f_result)
}

// ---------- numpy ----------

fn pairwise(a: &[f64]) -> f64 {
    let n = a.len();
    if n < 8 {
        let mut res = -0.0;
        for &x in a {
            res += x;
        }
        res
    } else if n <= 128 {
        let mut r = [0.0f64; 8];
        r.copy_from_slice(&a[..8]);
        let mut i = 8;
        while i < n - (n % 8) {
            for j in 0..8 {
                r[j] += a[i + j];
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        while i < n {
            res += a[i];
            i += 1;
        }
        res
    } else {
        let mut n2 = n / 2;
        n2 -= n2 % 8;
        pairwise(&a[..n2]) + pairwise(&a[n2..])
    }
}

/// np.sum of a contiguous float64 array (add.reduce: identity, then pairwise).
pub fn np_sum(a: &[f64]) -> f64 {
    0.0 + pairwise(a)
}

/// np.mean.
pub fn np_mean(a: &[f64]) -> f64 {
    np_sum(a) / a.len() as f64
}

/// np.median: the middle value, or the mean of the two middle values.
pub fn np_median(a: &[f64]) -> f64 {
    let mut v = a.to_vec();
    v.sort_by(|x, y| x.partial_cmp(y).unwrap());
    let n = v.len();
    // numpy takes the mean of the middle one or two (so a -0.0 middle gives 0.0)
    if n % 2 == 1 {
        np_mean(&v[n / 2..n / 2 + 1])
    } else {
        np_mean(&v[n / 2 - 1..n / 2 + 1])
    }
}

// ---------- formatting ----------

/// format(x, f".{prec}g").
pub fn fmt_g(x: f64, prec: usize) -> String {
    let p = prec.max(1);
    if x.is_nan() {
        return "nan".into();
    }
    if x.is_infinite() {
        return if x > 0.0 { "inf" } else { "-inf" }.into();
    }
    if x == 0.0 {
        return if x.is_sign_negative() { "-0" } else { "0" }.into();
    }
    let e_form = format!("{:.*e}", p - 1, x);
    let (mant, exp) = e_form.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    let strip = |s: &str| -> String {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s.to_string()
        }
    };
    if exp >= -4 && exp < p as i32 {
        strip(&format!("{:.*}", (p as i32 - 1 - exp) as usize, x))
    } else {
        let sign = if exp < 0 { '-' } else { '+' };
        format!("{}e{sign}{:02}", strip(mant), exp.abs())
    }
}

/// f"{x:.{prec}f}" (inf, -inf and nan as Python writes them).
pub fn fmt_f(x: f64, prec: usize) -> String {
    if x.is_nan() {
        "nan".into()
    } else if x.is_infinite() {
        if x > 0.0 { "inf" } else { "-inf" }.into()
    } else {
        format!("{x:.prec$}")
    }
}

// ---------- random.Random ----------

/// Python's random.Random (MT19937): seed(int), random(), shuffle().
pub struct PyRandom {
    mt: [u32; 624],
    index: usize,
}

impl PyRandom {
    pub fn new(seed: u64) -> PyRandom {
        let mut r = PyRandom { mt: [0; 624], index: 624 };
        // random.seed(int): init_by_array over the 32-bit words of abs(seed)
        let mut key: Vec<u32> = Vec::new();
        let mut s = seed;
        while s > 0 {
            key.push(s as u32);
            s >>= 32;
        }
        if key.is_empty() {
            key.push(0);
        }
        r.init_by_array(&key);
        r
    }

    fn init_genrand(&mut self, s: u32) {
        self.mt[0] = s;
        for i in 1..624 {
            self.mt[i] = 1812433253u32.wrapping_mul(self.mt[i - 1] ^ (self.mt[i - 1] >> 30)).wrapping_add(i as u32);
        }
        self.index = 624;
    }

    fn init_by_array(&mut self, key: &[u32]) {
        self.init_genrand(19650218);
        let (mut i, mut j) = (1usize, 0usize);
        let n = 624;
        let mut k = n.max(key.len());
        while k > 0 {
            self.mt[i] = (self.mt[i] ^ (self.mt[i - 1] ^ (self.mt[i - 1] >> 30)).wrapping_mul(1664525))
                .wrapping_add(key[j])
                .wrapping_add(j as u32);
            i += 1;
            j += 1;
            if i >= n {
                self.mt[0] = self.mt[n - 1];
                i = 1;
            }
            if j >= key.len() {
                j = 0;
            }
            k -= 1;
        }
        k = n - 1;
        while k > 0 {
            self.mt[i] = (self.mt[i] ^ (self.mt[i - 1] ^ (self.mt[i - 1] >> 30)).wrapping_mul(1566083941)).wrapping_sub(i as u32);
            i += 1;
            if i >= n {
                self.mt[0] = self.mt[n - 1];
                i = 1;
            }
            k -= 1;
        }
        self.mt[0] = 0x8000_0000;
    }

    fn genrand_u32(&mut self) -> u32 {
        const UPPER: u32 = 0x8000_0000;
        const LOWER: u32 = 0x7fff_ffff;
        const MATRIX_A: u32 = 0x9908_b0df;
        if self.index >= 624 {
            for kk in 0..624 {
                let y = (self.mt[kk] & UPPER) | (self.mt[(kk + 1) % 624] & LOWER);
                self.mt[kk] = self.mt[(kk + 397) % 624] ^ (y >> 1) ^ if y & 1 == 1 { MATRIX_A } else { 0 };
            }
            self.index = 0;
        }
        let mut y = self.mt[self.index];
        self.index += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^= y >> 18;
        y
    }

    /// random.random()
    pub fn random(&mut self) -> f64 {
        let a = self.genrand_u32() >> 5;
        let b = self.genrand_u32() >> 6;
        (a as f64 * 67108864.0 + b as f64) * (1.0 / 9007199254740992.0)
    }

    /// getrandbits(k), k <= 32
    fn getrandbits(&mut self, k: u32) -> u32 {
        assert!((1..=32).contains(&k));
        self.genrand_u32() >> (32 - k)
    }

    /// _randbelow_with_getrandbits(n)
    pub fn randbelow(&mut self, n: u32) -> u32 {
        if n == 0 {
            return 0;
        }
        let k = 32 - n.leading_zeros();
        let mut r = self.getrandbits(k);
        while r >= n {
            r = self.getrandbits(k);
        }
        r
    }

    /// random.shuffle(x)
    pub fn shuffle<T>(&mut self, x: &mut [T]) {
        for i in (1..x.len()).rev() {
            let j = self.randbelow(i as u32 + 1) as usize;
            x.swap(i, j);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn f(s: &str) -> f64 {
        s.parse().unwrap()
    }

    /// tests/data/pynum_vectors.tsv: KIND <tab> INPUT <tab> EXPECTED, written by
    /// tests/data/make_pynum_vectors.py with Python 3.12 and numpy 2.2 (floats as
    /// repr, which round-trips exactly).
    #[test]
    fn matches_python_vectors() {
        let text = include_str!("../tests/data/pynum_vectors.tsv");
        let mut n = 0;
        for line in text.lines().filter(|l| !l.starts_with('#')) {
            let p: Vec<&str> = line.split('\t').collect();
            let (kind, input, want) = (p[0], p[1], p[2]);
            let xs: Vec<f64> = if input.is_empty() { vec![] } else { input.split(',').map(f).collect() };
            let got = match kind {
                "stats" => format!("{:?}|{:?}|{:?}", mean(&xs), pstdev(&xs), median(&xs)),
                "np" => format!("{:?}|{:?}", np_mean(&xs), np_median(&xs)),
                "mean_int" => {
                    let v: Vec<i64> = input.split(',').map(|s| s.parse().unwrap()).collect();
                    format!("{:?}", mean_int(&v))
                }
                "sum" => {
                    let v: Vec<PyNum> = input
                        .split(',')
                        .map(|s| if s.contains(['.', 'e', 'n', 'i']) { PyNum::Float(f(s)) } else { PyNum::Int(s.parse().unwrap()) })
                        .collect();
                    match py_sum(&v) {
                        PyNum::Int(i) => i.to_string(),
                        PyNum::Float(x) => format!("{x:?}"),
                    }
                }
                "g6" => fmt_g(xs[0], 6),
                "g4" => fmt_g(xs[0], 4),
                "shuffle" => {
                    let seed: u64 = input.parse().unwrap();
                    let mut r = PyRandom::new(seed);
                    let mut v: Vec<usize> = (0..20).collect();
                    r.shuffle(&mut v);
                    let x = r.random();
                    format!("{}|{x:?}", v.iter().map(|i| i.to_string()).collect::<Vec<_>>().join(","))
                }
                _ => panic!("unknown kind {kind}"),
            };
            // Python's repr and Rust's {:?} agree for finite floats except in the
            // exponent form (1e-05 vs 1e-5) and a trailing ".0"
            let norm = |s: &str| s.replace("e-0", "e-").replace("e+", "e").replace(".0e", "e");
            assert_eq!(norm(&got), norm(want), "{kind}({input})");
            n += 1;
        }
        assert!(n > 600, "only {n} vectors");
    }
}
