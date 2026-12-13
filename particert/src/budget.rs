//! The uncertainty budget: one function per source, then the combination
//! (root-sum-square, Welch–Satterthwaite coverage factor).
//!
//! Every Type B term is a rectangular distribution: half the spread of the
//! mean diameter across an alternative choice, divided by sqrt(3).

use crate::image::{
    edge_fractions, included, isolated, probit, ImageResult, Sweep, NOMINAL, SWEEP_STEPS,
};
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
    /// Per fraction: (fraction, particles, raw mean nm, edge-model mean nm).
    pub sweep: Vec<(f64, usize, f64, f64)>,
}

pub(crate) fn edge(results: &[ImageResult], p: &Params) -> Edge {
    let fracs = edge_fractions(p.edge_range);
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
    Edge {
        u,
        ok,
        n_paired: paired.len(),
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
}
