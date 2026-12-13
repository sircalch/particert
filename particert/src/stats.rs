//! Deterministic statistics and bootstrap.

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
