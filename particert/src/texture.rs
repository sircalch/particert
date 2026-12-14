//! Background texture rejection.
//!
//! A grainy substrate segmented together with the particles produces many
//! small objects whose contrast is far below that of the particles. They
//! pass the Rose criterion because its noise estimate is taken from the
//! unlabelled background, which excludes the texture grains themselves. In
//! such an image the local contrasts of the detected objects form two
//! clearly separate populations. The split is found with minimum-error
//! (Kittler–Illingworth) thresholding of log contrast, which, unlike Otsu,
//! copes with very unequal group sizes (thousands of grains, a few
//! particles). The low group is rejected only when the two groups are far
//! apart (d' >= TEXTURE_DPRIME) and the faint group is large (>= 10 objects
//! and >= 20 % of them) and at least 2x fainter; a single contrast
//! population, however
//! broad, is never split.
//!
//! The threshold was set on one half of an expert-annotated set of 153 SEM
//! scans and checked on the other half (validation/segmentation_errors.py).

/// Minimum separation of the two log-contrast groups, in pooled standard
/// deviations, for the low group to be treated as background texture.
pub const TEXTURE_DPRIME: f64 = 5.0;
/// The faint (texture) group must hold at least this many objects and this
/// fraction of all objects: a few faint particles (small, heavily blurred)
/// form a tight group that would look far apart, and removing them would
/// bias the mean upwards. The bright (particle) group needs only a few
/// members, since a texture field may hold very few particles.
const MIN_LOW_GROUP: usize = 10;
const MIN_LOW_FRACTION: f64 = 0.2;
const MIN_HIGH_GROUP: usize = 3;
/// Floor of the group SD in log units (avoids degenerate zero-width groups:
/// near-identical contrasts would otherwise look infinitely far apart).
const MIN_SD: f64 = 0.05;
/// The particle group's typical contrast must be at least this multiple of
/// the texture group's (about 10x on the expert scans).
pub const MIN_CONTRAST_RATIO: f64 = 2.0;

/// Returns (contrast threshold, d') when the contrasts form two separate
/// populations; objects with contrast below the threshold are texture.
pub fn texture_split(contrasts: &[f64]) -> Option<(f64, f64)> {
    let mut x: Vec<f64> = contrasts
        .iter()
        .filter(|c| c.is_finite())
        .map(|c| c.max(1e-3).ln())
        .collect();
    let n = x.len();
    let lo = MIN_LOW_GROUP.max((MIN_LOW_FRACTION * n as f64).ceil() as usize);
    if n < lo + MIN_HIGH_GROUP {
        return None;
    }
    x.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let (mut s, mut s2) = (vec![0.0; n + 1], vec![0.0; n + 1]);
    for i in 0..n {
        s[i + 1] = s[i] + x[i];
        s2[i + 1] = s2[i] + x[i] * x[i];
    }
    let stats = |a: usize, b: usize| {
        let k = (b - a) as f64;
        let m = (s[b] - s[a]) / k;
        let v = ((s2[b] - s2[a]) / k - m * m).max(0.0);
        (m, v)
    };
    let mut best: Option<(f64, usize)> = None;
    for i in lo..=n - MIN_HIGH_GROUP {
        let (p1, p2) = (i as f64 / n as f64, (n - i) as f64 / n as f64);
        let (_, v1) = stats(0, i);
        let (_, v2) = stats(i, n);
        let (sd1, sd2) = (v1.sqrt().max(MIN_SD), v2.sqrt().max(MIN_SD));
        let j = p1 * sd1.ln() + p2 * sd2.ln() - p1 * p1.ln() - p2 * p2.ln();
        if best.is_none_or(|(bj, _)| j < bj) {
            best = Some((j, i));
        }
    }
    let (_, i) = best?;
    let ((m1, v1), (m2, v2)) = (stats(0, i), stats(i, n));
    let (v1, v2) = (v1.max(MIN_SD * MIN_SD), v2.max(MIN_SD * MIN_SD));
    let d = (m2 - m1) / ((v1 + v2) / 2.0).sqrt();
    (d >= TEXTURE_DPRIME && (m2 - m1).exp() >= MIN_CONTRAST_RATIO)
        .then(|| (((x[i - 1] + x[i]) / 2.0).exp(), d))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::stats::Rng;
    use crate::testutil::unif;

    fn lognormal(rng: &mut Rng, median: f64, s: f64, n: usize) -> Vec<f64> {
        (0..n)
            .map(|_| {
                // Box-Muller
                let (a, b) = (unif(rng).max(1e-12), unif(rng));
                median * (s * (-2.0 * a.ln()).sqrt() * (std::f64::consts::TAU * b).cos()).exp()
            })
            .collect()
    }

    #[test]
    fn separates_faint_texture_from_bright_particles() {
        let mut rng = Rng::new(5);
        // 2000 texture grains (contrast ~7) and 20 particles (~80).
        let mut c = lognormal(&mut rng, 7.0, 0.3, 2000);
        c.extend(lognormal(&mut rng, 80.0, 0.3, 20));
        let (cut, d) = texture_split(&c).expect("two populations");
        assert!(cut > 15.0 && cut < 50.0, "cut {cut}");
        assert!(d >= TEXTURE_DPRIME);
        assert_eq!(c.iter().filter(|&&x| x >= cut).count(), 20);
    }

    #[test]
    fn never_splits_one_population() {
        let mut rng = Rng::new(9);
        for &(s, n) in &[(0.2, 50), (0.5, 500), (0.8, 2000), (0.05, 30)] {
            let c = lognormal(&mut rng, 60.0, s, n);
            assert!(
                texture_split(&c).is_none(),
                "split one population s {s} n {n}"
            );
        }
        assert!(texture_split(&[50.0; 5]).is_none());
        // Near-identical contrasts (clean synthetic image): never split.
        let c: Vec<f64> = (0..25).map(|i| 139.0 + 0.15 * i as f64).collect();
        assert!(
            texture_split(&c).is_none(),
            "split near-identical contrasts"
        );
        // A few faint real particles below a bright population: kept.
        let mut c = lognormal(&mut rng, 60.0, 0.15, 300);
        c.extend([8.0, 8.5, 9.0, 7.5, 8.2, 9.1]);
        assert!(
            texture_split(&c).is_none(),
            "split off a few faint particles"
        );
        assert!(texture_split(&[50.0; 40]).is_none());
    }
}
