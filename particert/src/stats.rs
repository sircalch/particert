//! Deterministic statistics and bootstrap.

/// sqrt(3): divisor of a rectangular distribution's half-width.
pub const SQRT3: f64 = 1.732_050_807_568_877_2;

/// SplitMix64: tiny, deterministic, platform-independent RNG.
pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Self {
        Rng(seed)
    }
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    pub fn below(&mut self, n: usize) -> usize {
        (self.next_u64() % n as u64) as usize
    }
}

pub fn mean(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / v.len() as f64
}

pub fn sd(v: &[f64]) -> f64 {
    if v.len() < 2 {
        return 0.0;
    }
    let m = mean(v);
    (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (v.len() - 1) as f64).sqrt()
}

/// Linear-interpolated quantile of an already sorted slice.
pub fn quantile_sorted(s: &[f64], q: f64) -> f64 {
    if s.is_empty() {
        return f64::NAN;
    }
    let pos = q * (s.len() - 1) as f64;
    let (lo, hi) = (pos.floor() as usize, pos.ceil() as usize);
    s[lo] + (s[hi] - s[lo]) * (pos - lo as f64)
}

pub fn sorted(v: &[f64]) -> Vec<f64> {
    let mut s = v.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap());
    s
}

#[derive(Clone, Copy, Debug)]
pub struct Summary {
    pub mean: f64,
    pub sd: f64,
    pub median: f64,
    pub d10: f64,
    pub d90: f64,
    pub gmean: f64,
    pub gsd: f64,
}

pub fn summarize(v: &[f64]) -> Summary {
    let s = sorted(v);
    let logs: Vec<f64> = v.iter().map(|x| x.ln()).collect();
    Summary {
        mean: mean(v),
        sd: sd(v),
        median: quantile_sorted(&s, 0.5),
        d10: quantile_sorted(&s, 0.1),
        d90: quantile_sorted(&s, 0.9),
        gmean: mean(&logs).exp(),
        gsd: sd(&logs).exp(),
    }
}

/// Bootstrap replicates of `summarize`. With `cluster = true` whole images
/// are resampled (captures between-image variability); otherwise particles.
pub fn bootstrap(groups: &[Vec<f64>], cluster: bool, b: usize, seed: u64) -> Vec<Summary> {
    let mut rng = Rng::new(seed);
    let flat: Vec<f64> = groups.iter().flatten().copied().collect();
    let mut out = Vec::with_capacity(b);
    let mut buf = Vec::with_capacity(flat.len());
    while out.len() < b {
        buf.clear();
        if cluster {
            for _ in 0..groups.len() {
                buf.extend_from_slice(&groups[rng.below(groups.len())]);
            }
        } else {
            for _ in 0..flat.len() {
                buf.push(flat[rng.below(flat.len())]);
            }
        }
        if buf.len() >= 2 {
            out.push(summarize(&buf));
        }
    }
    out
}

/// 95 % percentile interval of a statistic across bootstrap replicates.
pub fn ci95(reps: &[Summary], f: impl Fn(&Summary) -> f64) -> (f64, f64) {
    let s = sorted(&reps.iter().map(&f).collect::<Vec<_>>());
    (quantile_sorted(&s, 0.025), quantile_sorted(&s, 0.975))
}

pub fn sd_of(reps: &[Summary], f: impl Fn(&Summary) -> f64) -> f64 {
    sd(&reps.iter().map(f).collect::<Vec<_>>())
}

/// ln Gamma (Lanczos, g = 7).
fn ln_gamma(x: f64) -> f64 {
    const C: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        return (std::f64::consts::PI / (std::f64::consts::PI * x).sin()).ln() - ln_gamma(1.0 - x);
    }
    let x = x - 1.0;
    let t = x + 7.5;
    let s = C[1..]
        .iter()
        .enumerate()
        .fold(C[0], |s, (i, c)| s + c / (x + i as f64 + 1.0));
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + s.ln()
}

/// Regularized incomplete beta I_x(a, b) (continued fraction, Lentz).
fn inc_beta(x: f64, a: f64, b: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    if x > (a + 1.0) / (a + b + 2.0) {
        return 1.0 - inc_beta(1.0 - x, b, a);
    }
    let front =
        (ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp() / a;
    let tiny = 1e-300;
    let (mut c, mut d) = (1.0, 1.0 - (a + b) * x / (a + 1.0));
    if d.abs() < tiny {
        d = tiny;
    }
    d = 1.0 / d;
    let mut f = d;
    for m in 1..300 {
        let m = m as f64;
        for k in 0..2 {
            let num = if k == 0 {
                m * (b - m) * x / ((a + 2.0 * m - 1.0) * (a + 2.0 * m))
            } else {
                -(a + m) * (a + b + m) * x / ((a + 2.0 * m) * (a + 2.0 * m + 1.0))
            };
            d = 1.0 + num * d;
            if d.abs() < tiny {
                d = tiny;
            }
            c = 1.0 + num / c;
            if c.abs() < tiny {
                c = tiny;
            }
            d = 1.0 / d;
            f *= c * d;
        }
        if (c * d - 1.0).abs() < 1e-15 {
            break;
        }
    }
    front * f
}

/// Two-sided 95 % quantile of Student's t with `nu` degrees of freedom
/// (t such that P(|T| <= t) = 0.95). Infinite nu gives 1.959964.
pub fn t95(nu: f64) -> f64 {
    if !(nu < 1e7) {
        return 1.959_963_984_540_054;
    }
    let nu = nu.max(1.0);
    // P(|T| > t) = I_{nu/(nu+t^2)}(nu/2, 1/2); bisection on t.
    let tail = |t: f64| inc_beta(nu / (nu + t * t), 0.5 * nu, 0.5);
    let (mut lo, mut hi) = (1.9, 200.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if tail(mid) > 0.05 {
            lo = mid
        } else {
            hi = mid
        }
    }
    0.5 * (lo + hi)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn student_t_quantiles() {
        for &(nu, t) in &[
            (1.0, 12.706_204_7),
            (2.0, 4.302_652_7),
            (4.0, 2.776_445_1),
            (10.0, 2.228_138_9),
            (30.0, 2.042_272_5),
            (1000.0, 1.962_339_3),
        ] {
            assert!((t95(nu) - t).abs() < 1e-5, "t95({nu}) = {}", t95(nu));
        }
        assert!((t95(f64::INFINITY) - 1.959_964).abs() < 1e-6);
    }
}
