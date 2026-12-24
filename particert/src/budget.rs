//! The uncertainty budget: one function per source, then the combination
//! (root-sum-square, Welch–Satterthwaite coverage factor).
//!
//! Every Type B term is a rectangular distribution: half the spread of the
//! mean diameter across an alternative choice, divided by sqrt(3).

use crate::image::{
    edge_fractions, included, isolated, probit, ImageResult, Sweep, NOMINAL, SWEEP_STEPS,
};
use crate::measure::Particle;
use crate::params::Params;
use crate::stats::{self, Summary, SQRT3};

/// One line of the budget.
#[derive(Clone, Debug)]
pub(crate) struct Term {
    pub source: &'static str,
    /// "A" (statistical) or "B" (other means).
    pub kind: &'static str,
    /// Standard uncertainty in nm.
    pub u: f64,
    pub basis: String,
}

/// Half-range of a set of means over sqrt(3); None with fewer than two.
fn rect(means: &[f64]) -> Option<f64> {
    if means.len() < 2 {
        return None;
    }
    let (lo, hi) = means
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| {
            (a.min(x), b.max(x))
        });
    Some((hi - lo) / (2.0 * SQRT3))
}

/// Term 1 — Sampling: bootstrap of the mean, over images when there are >= 3
/// (between-field variability), otherwise over particles.
pub(crate) struct Sampling {
    pub u: f64,
    pub cluster: bool,
    pub reps: Vec<Summary>,
    /// Degrees of freedom of the Type A estimate.
    pub nu: f64,
}

pub(crate) fn sampling(groups: &[Vec<f64>], p: &Params) -> Sampling {
    let n_img = groups.len();
    let n: usize = groups.iter().map(|g| g.len()).sum();
    let cluster = n_img >= 3;
    let reps = stats::bootstrap(groups, cluster, p.bootstrap.max(100), p.seed);
    let u = stats::sd_of(&reps, |s| s.mean);
    let nu = if cluster {
        (n_img - 1) as f64
    } else {
        (n - 1) as f64
    };
    Sampling {
        u,
        cluster,
        reps,
        nu,
    }
}

/// Term 2 — Edge criterion. The same particles (included at the nominal criterion
/// and measurable at every fraction) are followed across the threshold
/// sweep. With the Gaussian edge model every fraction f gives its own
/// estimate of the true diameter, D(f) + 2 sigma probit(f) + sigma^2 / R(f);
/// for a truly Gaussian edge these agree, so their spread measures how far
/// the real edge departs from the model (rims, halos, asymmetric edges).
pub(crate) struct Edge {
    pub u: f64,
    /// False when fewer than two particles survive the whole sweep: the
    /// term is then not evaluated and the result is not certified.
    pub ok: bool,
    pub n_paired: usize,
    /// Edge-definition term: half the change of the raw mean ECD between
    /// edge levels level ± edge_level_u (0 when edge_level_u = 0), and the
    /// two raw means.
    pub u_definition: f64,
    pub definition_means: (f64, f64),
    /// Per fraction: (fraction, particles, raw mean nm, edge-model mean nm).
    pub sweep: Vec<(f64, usize, f64, f64)>,
}

pub(crate) fn edge(results: &[ImageResult], p: &Params) -> Edge {
    let fracs = edge_fractions(p.edge_level, p.edge_range);
    type Paired<'a> = (f64, &'a Sweep, Option<(f64, f64)>);
    let paired: Vec<Paired> = results
        .iter()
        .flat_map(|r| {
            r.comps
                .iter()
                .zip(&r.blur)
                .filter(|(c, _)| {
                    c.iter().all(|q| q.is_some()) && included(c[NOMINAL].as_ref().unwrap(), p)
                })
                .map(move |(c, b)| (r.pixel_size_nm, c, *b))
        })
        .collect();
    let model_d = |c: &Sweep, b: Option<(f64, f64)>, k: usize| -> f64 {
        let q = c[k].as_ref().unwrap();
        match b {
            Some((sg, d)) if p.blur_correction && d > 0.0 => {
                q.ecd_px + 2.0 * sg * probit(fracs[k]) + sg * sg / (q.ecd_px / 2.0)
            }
            _ => q.ecd_px,
        }
    };
    let mean_or_nan = |v: &[f64]| {
        if v.is_empty() {
            f64::NAN
        } else {
            stats::mean(v)
        }
    };
    let sweep: Vec<(f64, usize, f64, f64)> = (0..SWEEP_STEPS)
        .map(|k| {
            let raw: Vec<f64> = paired
                .iter()
                .map(|(s, c, _)| c[k].as_ref().unwrap().ecd_px * s)
                .collect();
            let model: Vec<f64> = paired
                .iter()
                .map(|(s, c, b)| model_d(c, *b, k) * s)
                .collect();
            (fracs[k], raw.len(), mean_or_nan(&raw), mean_or_nan(&model))
        })
        .collect();
    let means: Vec<f64> = sweep
        .iter()
        .map(|s| s.3)
        .filter(|x| x.is_finite())
        .collect();
    let ok = paired.len() >= 2 && means.len() == SWEEP_STEPS;
    let u = if ok { rect(&means).unwrap_or(0.0) } else { 0.0 };
    // Raw mean ECD at an arbitrary level inside the sweep (linear interpolation).
    let raw_at = |f: f64| -> f64 {
        let k = sweep
            .windows(2)
            .position(|w| f <= w[1].0 + 1e-12)
            .unwrap_or(SWEEP_STEPS - 2);
        let (a, b) = (&sweep[k], &sweep[k + 1]);
        a.2 + (b.2 - a.2) * (f - a.0) / (b.0 - a.0)
    };
    let (u_definition, definition_means) = if ok && p.edge_level_u > 0.0 {
        let (lo, hi) = (
            raw_at(p.edge_level - p.edge_level_u),
            raw_at(p.edge_level + p.edge_level_u),
        );
        ((lo - hi).abs() / 2.0, (lo, hi))
    } else {
        (0.0, (f64::NAN, f64::NAN))
    };
    Edge {
        u,
        ok,
        n_paired: paired.len(),
        u_definition,
        definition_means,
        sweep,
    }
}

/// Term 3 — Diameter definition: ECD vs mean Feret on the same contours. The
/// half-difference is the half-width of the rectangle.
pub(crate) fn definition(results: &[ImageResult], p: &Params, m: f64) -> (f64, f64) {
    let feret: Vec<f64> = results
        .iter()
        .flat_map(|r| {
            r.nominal()
                .filter(|q| included(q, p))
                .map(move |q| 0.5 * (q.feret_max_px + q.feret_min_px) * r.pixel_size_nm)
        })
        .collect();
    let m_feret = stats::mean(&feret);
    ((m - m_feret).abs() / (2.0 * SQRT3), m_feret)
}

/// Term 3b — Blur-curvature correction, known to about ±50 %.
pub(crate) struct Blur {
    pub u: f64,
    pub mean_corr_nm: f64,
    /// Median effective blur sigma (px); NaN when no particle had one.
    pub sigma_median_px: f64,
    pub n_uncorrected: usize,
    pub n: usize,
}

pub(crate) fn blur(results: &[ImageResult], p: &Params) -> Blur {
    let incl: Vec<(f64, f64, f64)> = results
        .iter()
        .flat_map(|r| {
            r.comps.iter().zip(&r.blur).filter_map(move |(c, b)| {
                let q = c[NOMINAL].as_ref()?;
                let (sg, d) = (*b)?;
                included(q, p).then_some((sg, d * r.pixel_size_nm, q.ecd_px / 2.0))
            })
        })
        .collect();
    let mean_corr_nm = if incl.is_empty() {
        0.0
    } else {
        incl.iter().map(|x| x.1).sum::<f64>() / incl.len() as f64
    };
    let sigma_median_px = stats::quantile_sorted(
        &stats::sorted(&incl.iter().map(|x| x.0).collect::<Vec<_>>()),
        0.5,
    );
    Blur {
        u: 0.5 * mean_corr_nm / SQRT3,
        mean_corr_nm,
        sigma_median_px,
        n_uncorrected: incl.iter().filter(|x| x.2 < 3.0 * x.0).count(),
        n: incl.len(),
    }
}

/// Term 3c — Touching particles: the mean with stricter and looser aggregate
/// (solidity) and fragment cut-offs. Zero when all particles are isolated.
pub(crate) fn touching(results: &[ImageResult], p: &Params) -> f64 {
    let mean_at = |cut: f64, fr: f64| -> Option<f64> {
        let v: Vec<f64> = results
            .iter()
            .flat_map(|r| {
                r.nominal()
                    .filter(move |q| isolated(q, cut, fr))
                    .map(move |q| q.ecd_px * r.pixel_size_nm)
            })
            .collect();
        (v.len() >= 2).then(|| stats::mean(&v))
    };
    let fr = p.fragment_ratio;
    let mut cuts = vec![(0.90, fr), (p.aggregate_solidity, fr), (0.99, fr)];
    if fr > 0.0 {
        cuts.push((p.aggregate_solidity, 0.10));
        cuts.push((p.aggregate_solidity, 0.20));
    }
    let means: Vec<f64> = cuts.iter().filter_map(|&(c, f)| mean_at(c, f)).collect();
    rect(&means).unwrap_or(0.0)
}

/// Small low-contrast objects among the measured particles (see
/// `texture::small_faint_group`), pooled over the images where such a group
/// was found.
pub(crate) struct SmallFaint {
    /// Standard uncertainty (nm): the difference between the mean with and
    /// without the group as the half-width of a rectangular distribution.
    pub u: f64,
    pub n_faint: usize,
    pub n_all: usize,
    pub n_images: usize,
    pub mean_without: f64,
}

/// Term 3e — Small faint objects: they may be particles or debris/texture
/// a person would not count, and the image alone cannot tell. The reported
/// mean includes them; the mean without them bounds the alternative.
pub(crate) fn small_faint(results: &[ImageResult], p: &Params) -> Option<SmallFaint> {
    let (mut all, mut kept, mut n_images) = (Vec::new(), Vec::new(), 0);
    for r in results {
        let qs: Vec<Particle> = r.nominal().filter(|q| included(q, p)).collect();
        let c: Vec<f64> = qs.iter().map(|q| q.contrast).collect();
        let a: Vec<f64> = qs.iter().map(|q| q.area_px as f64).collect();
        let cut = if c.iter().all(|v| v.is_finite()) {
            crate::texture::small_faint_group(&c, &a)
        } else {
            None
        };
        n_images += usize::from(cut.is_some());
        for q in &qs {
            let d = q.ecd_px * r.pixel_size_nm;
            all.push(d);
            if cut.is_none_or(|cut| q.contrast >= cut) {
                kept.push(d);
            }
        }
    }
    if n_images == 0 || kept.len() < 2 {
        return None;
    }
    let (m_all, m_kept) = (stats::mean(&all), stats::mean(&kept));
    Some(SmallFaint {
        u: (m_all - m_kept).abs() / SQRT3,
        n_faint: all.len() - kept.len(),
        n_all: all.len(),
        n_images,
        mean_without: m_kept,
    })
}

/// Term 3d — Particle splitting: raw nominal mean ECD at neck ratio -/0/+ range.
pub(crate) fn splitting(results: &[ImageResult], p: &Params) -> f64 {
    let raw: Vec<f64> = results
        .iter()
        .flat_map(|r| {
            r.comps
                .iter()
                .filter_map(|c| c[NOMINAL].as_ref())
                .filter(|q| included(q, p))
                .map(move |q| q.ecd_px * r.pixel_size_nm)
        })
        .collect();
    let mut means = vec![stats::mean(&raw)];
    for k in 0..2 {
        let v: Vec<f64> = results
            .iter()
            .flat_map(|r| r.alt_split.get(k).cloned().unwrap_or_default())
            .collect();
        if v.len() >= 2 {
            means.push(stats::mean(&v));
        }
    }
    rect(&means).unwrap_or(0.0)
}

/// Term 5 — Border exclusion. Particles touching the image border are
/// dropped, and a particle of bounding box w x h is kept only when it falls
/// in a (W - w - 1)(H - h - 1) window of positions, so large particles are
/// under-represented. The Miles–Lantuéjoul estimator weights each kept
/// particle by the inverse of that window (Horvitz–Thompson), which is
/// unbiased for the number-weighted population mean. Returns the correction
/// (weighted minus plain mean, nm), and its uncertainty (±50 %, rectangular).
pub(crate) fn border(results: &[ImageResult], p: &Params, m_raw: f64) -> (f64, f64) {
    if !p.border_correction {
        return (0.0, 0.0);
    }
    let kept: Vec<(f64, f64)> = results
        .iter()
        .flat_map(|r| {
            let (w, h) = (r.loaded.image.w as f64, r.loaded.image.h as f64);
            r.nominal().filter(|q| included(q, p)).map(move |q| {
                let win = (w - q.bbox_w_px as f64 - 1.0) * (h - q.bbox_h_px as f64 - 1.0);
                (q.ecd_px * r.pixel_size_nm, win)
            })
        })
        .collect();
    let Some(m_ml) = miles_lantuejoul_mean(&kept) else {
        return (0.0, 0.0);
    };
    let delta = m_ml - m_raw;
    (delta, 0.5 * delta.abs() / SQRT3)
}

/// Horvitz–Thompson mean of (diameter, window of admissible positions)
/// pairs: each particle weighted by 1 / window. None when no window is > 0.
pub(crate) fn miles_lantuejoul_mean(kept: &[(f64, f64)]) -> Option<f64> {
    let (sw, swd) = kept
        .iter()
        .filter(|x| x.1 > 0.0)
        .fold((0.0, 0.0), |(a, b), &(d, win)| (a + 1.0 / win, b + d / win));
    (sw > 0.0).then_some(swd / sw)
}

/// Term 4 — Calibration: relative pixel-size uncertainty, enlarged when a user
/// value disagrees with the metadata. Returns (u, relative u, discrepancy).
pub(crate) fn calibration(results: &[ImageResult], p: &Params, m: f64) -> (f64, f64, f64) {
    let max_disc = results
        .iter()
        .filter_map(|r| r.scale_discrepancy)
        .fold(0.0, f64::max);
    let rel = p.cal_rel_u.max(max_disc / SQRT3);
    (m * rel, rel, max_disc)
}

/// Combined and expanded uncertainty.
pub(crate) struct Combined {
    pub uc: f64,
    /// Welch–Satterthwaite effective degrees of freedom (infinite when the
    /// Type A term is zero).
    pub nu_eff: f64,
    pub k: f64,
    pub big_u: f64,
    pub dominant: &'static str,
}

/// Root-sum-square of the terms; k = t95(nu_eff), never below 2. Only the
/// sampling term (Type A, `nu_a` degrees of freedom) is finite; Type B
/// terms count as exactly known.
pub(crate) fn combine(terms: &[Term], u_a: f64, nu_a: f64) -> Combined {
    let uc = terms.iter().map(|t| t.u * t.u).sum::<f64>().sqrt();
    let nu_eff = if u_a > 0.0 && uc > 0.0 {
        (uc.powi(4) / (u_a.powi(4) / nu_a)).min(1e9)
    } else {
        f64::INFINITY
    };
    let k = stats::t95(nu_eff).max(2.0);
    let dominant = terms
        .iter()
        .max_by(|a, b| a.u.total_cmp(&b.u))
        .map(|t| t.source)
        .unwrap_or("none");
    Combined {
        uc,
        nu_eff,
        k,
        big_u: k * uc,
        dominant,
    }
}

/// Monte Carlo check of the GUM uncertainty framework (JCGM 101:2008, §8).
///
/// Each draw adds to the mean: a sampling deviation drawn from the bootstrap
/// replicates (their empirical shape, not a normal), a normal calibration
/// error, and a uniform deviation of half-width sqrt(3) u for every other
/// Type B term (the rectangular distributions the budget assumes). The
/// probabilistically symmetric 95 % interval of the draws is compared with
/// mean ± U; the numerical tolerance follows u_c quoted to two significant
/// digits.
pub(crate) struct MonteCarlo {
    pub draws: usize,
    pub interval: (f64, f64),
    pub tolerance: f64,
    /// Both ends agree within the tolerance (JCGM 101 §8 validation).
    pub validated: bool,
    /// mean ± U contains the Monte Carlo interval (within the tolerance).
    pub covered: bool,
    /// Half-width needed for mean ± U to contain the Monte Carlo interval.
    pub u_needed: f64,
}

pub(crate) fn monte_carlo(
    terms: &[Term],
    sampling_devs: &[f64],
    m: f64,
    big_u: f64,
    seed: u64,
    draws: usize,
) -> MonteCarlo {
    let mut rng = stats::Rng::new(seed ^ 0x6A09_E667_F3BC_C908);
    let mut unif = || ((rng.next_u64() >> 11) as f64 + 0.5) / (1u64 << 53) as f64;
    let uc = terms.iter().map(|t| t.u * t.u).sum::<f64>().sqrt();
    let mut y: Vec<f64> = (0..draws)
        .map(|_| {
            let mut v = m;
            for t in terms {
                v += match t.source {
                    "sampling" if !sampling_devs.is_empty() => {
                        sampling_devs[((unif() * sampling_devs.len() as f64) as usize)
                            .min(sampling_devs.len() - 1)]
                    }
                    "sampling" | "calibration" | "edge_definition" | "segmentation" => {
                        // Box-Muller.
                        let (a, b) = (unif(), unif());
                        t.u * (-2.0 * a.ln()).sqrt() * (std::f64::consts::TAU * b).cos()
                    }
                    _ => t.u * SQRT3 * (2.0 * unif() - 1.0),
                };
            }
            v
        })
        .collect();
    y.sort_by(f64::total_cmp);
    let (lo, hi) = (
        stats::quantile_sorted(&y, 0.025),
        stats::quantile_sorted(&y, 0.975),
    );
    let tolerance = if uc > 0.0 {
        0.5 * 10f64.powf(uc.log10().floor() - 1.0)
    } else {
        0.0
    };
    MonteCarlo {
        draws,
        interval: (lo, hi),
        tolerance,
        validated: ((m - big_u) - lo).abs() <= tolerance && ((m + big_u) - hi).abs() <= tolerance,
        covered: lo >= m - big_u - tolerance && hi <= m + big_u + tolerance,
        u_needed: (m - lo).max(hi - m),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn t(u: f64, kind: &'static str) -> Term {
        Term {
            source: if kind == "A" {
                "sampling"
            } else {
                "calibration"
            },
            kind,
            u,
            basis: String::new(),
        }
    }

    #[test]
    fn rectangular_half_range() {
        assert_eq!(rect(&[1.0]), None);
        assert!((rect(&[10.0, 12.0, 11.0]).unwrap() - 1.0 / SQRT3).abs() < 1e-15);
    }

    #[test]
    fn welch_satterthwaite() {
        // Type A only, 2 degrees of freedom: k = t95(2) = 4.303.
        let c = combine(&[t(1.0, "A")], 1.0, 2.0);
        assert!((c.k - 4.302_652_7).abs() < 1e-5 && (c.nu_eff - 2.0).abs() < 1e-12);
        // Equal A and B: nu_eff = (2 u^2)^2 / (u^4 / 2) = 8.
        let c = combine(&[t(1.0, "A"), t(1.0, "B")], 1.0, 2.0);
        assert!((c.nu_eff - 8.0).abs() < 1e-9 && (c.uc - 2f64.sqrt()).abs() < 1e-15);
        // Large nu: the floor k = 2 applies.
        let c = combine(&[t(1.0, "A"), t(5.0, "B")], 1.0, 30.0);
        assert_eq!(c.k, 2.0);
        assert_eq!(c.dominant, "calibration");
    }

    #[test]
    fn miles_lantuejoul_removes_border_bias() {
        // Stationary disks on a large plane, viewed through a 200 x 200 px
        // frame; a disk is kept when its bounding box does not reach the
        // frame's outer pixel rows/columns. Diameters 4..60 px, uniform.
        let mut rng = stats::Rng::new(9);
        let mut u = || ((rng.next_u64() >> 11) as f64) / (1u64 << 53) as f64;
        let (fw, n) = (200.0, 400_000);
        let (mut kept, mut all) = (Vec::new(), 0.0);
        for _ in 0..n {
            let d: f64 = 4.0 + 56.0 * u();
            all += d;
            let (x, y) = (-80.0 + (fw + 160.0) * u(), -80.0 + (fw + 160.0) * u());
            let b = d.ceil();
            let (x0, y0) = ((x - b / 2.0).floor(), (y - b / 2.0).floor());
            if x0 >= 1.0 && y0 >= 1.0 && x0 + b <= fw - 1.0 && y0 + b <= fw - 1.0 {
                kept.push((d, (fw - b - 1.0) * (fw - b - 1.0)));
            }
        }
        let truth = all / n as f64;
        let plain = kept.iter().map(|k| k.0).sum::<f64>() / kept.len() as f64;
        let ml = miles_lantuejoul_mean(&kept).unwrap();
        assert!(plain < truth - 2.0, "plain {plain} vs {truth}");
        assert!((ml - truth).abs() < 0.15, "ML {ml} vs {truth}");
        assert_eq!(miles_lantuejoul_mean(&[(5.0, 0.0)]), None);
    }

    fn rect_term(u: f64) -> Term {
        Term {
            source: "edge_criterion",
            kind: "B",
            u,
            basis: String::new(),
        }
    }

    #[test]
    fn monte_carlo_matches_known_distributions() {
        // One normal term: the 95 % interval is ±1.96 u, inside ±2 u.
        let mc = monte_carlo(&[t(1.0, "B")], &[], 10.0, 2.0, 1, 200_000);
        assert!(
            (mc.interval.1 - 10.0 - 1.96).abs() < 0.03,
            "{:?}",
            mc.interval
        );
        assert!(mc.covered);
        // One rectangular term: 95 % of a uniform of half-width sqrt(3) u is
        // ±0.95 sqrt(3) u = ±1.645 u; k = 2 is conservative but covers.
        let mc = monte_carlo(&[rect_term(1.0)], &[], 0.0, 2.0, 2, 200_000);
        assert!((mc.interval.1 - 0.95 * SQRT3).abs() < 0.02 && mc.covered && !mc.validated);
        // A heavy-tailed sampling distribution is not covered by k = 2.
        let devs: Vec<f64> = (0..1000)
            .map(|i| if i % 20 == 0 { 8.0 } else { 0.0 })
            .collect();
        let mc = monte_carlo(
            &[Term {
                source: "sampling",
                kind: "A",
                u: 1.7,
                basis: String::new(),
            }],
            &devs,
            0.0,
            3.4,
            3,
            50_000,
        );
        assert!(!mc.covered && mc.u_needed >= 7.9);
    }
}
