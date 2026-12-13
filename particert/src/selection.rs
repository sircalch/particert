//! Size-selection test by spike-in recovery.
//!
//! Clean particles already accepted by PartiCert are cut out with their soft
//! edge, rescaled to random target sizes and pasted back into the same
//! images. A spike lands in an agglomerate (touching existing particles)
//! with the probability that real foreground lies in agglomerates, otherwise
//! on clear background. The images are segmented again and the fraction of
//! spikes recovered as included particles of the right size gives the
//! capture probability p(D). A logistic fit in log D tells whether capture
//! depends on size; the inverse-probability-weighted mean shows how far the
//! captured mean may be from the population mean.
//!
//! The test detects selection; it does not certify a corrected mean. The
//! difference between the raw and the corrected mean enters the budget as
//! a rectangular term, and a size-selective result is flagged.

use crate::analysis::{isolated, nominal_particles, Params};
use crate::image_io::GrayImage;
use crate::stats::Rng;

pub(crate) const P_FLOOR: f64 = 0.05;
const OVERLAP: (f64, f64) = (0.20, 0.55);
const MARGIN: usize = 4;

pub(crate) struct Donor {
    w: usize,
    h: usize,
    int: Vec<f32>,
    alpha: Vec<f32>,
    d_px: f64,
}

/// One spike: true ECD (px of its image), whether it was recovered and
/// whether it was placed in contact with existing particles.
pub(crate) struct Outcome {
    pub d_true_nm: f64,
    pub recovered: bool,
    pub contact: bool,
}

fn dilate4(m: &[bool], w: usize, h: usize, iter: usize) -> Vec<bool> {
    let mut a = m.to_vec();
    for _ in 0..iter {
        let prev = a.clone();
        for y in 0..h {
            for x in 0..w {
                let i = y * w + x;
                if prev[i] {
                    continue;
                }
                a[i] = (x > 0 && prev[i - 1])
                    || (x + 1 < w && prev[i + 1])
                    || (y > 0 && prev[i - w])
                    || (y + 1 < h && prev[i + w]);
            }
        }
    }
    a
}

/// Cut-outs of clean particles: `parts` holds (nominal contour pixels, ECD px).
pub(crate) fn donors(
    raw: &GrayImage,
    owner: &[u32],
    parts: &[(u32, &Vec<usize>, f64)],
    bg: f32,
    fg: f32,
) -> Vec<Donor> {
    let (w, h) = (raw.w, raw.h);
    let span = if (fg - bg).abs() > f32::EPSILON {
        fg - bg
    } else {
        return Vec::new();
    };
    parts
        .iter()
        .filter_map(|&(id, pix, d_px)| {
            let (mut x0, mut y0, mut x1, mut y1) = (usize::MAX, usize::MAX, 0, 0);
            for &i in pix {
                let (x, y) = (i % w, i / w);
                x0 = x0.min(x);
                y0 = y0.min(y);
                x1 = x1.max(x);
                y1 = y1.max(y);
            }
            if x0 < MARGIN || y0 < MARGIN || x1 + MARGIN >= w || y1 + MARGIN >= h {
                return None;
            }
            let (bx0, by0) = (x0 - MARGIN, y0 - MARGIN);
            let (bw, bh) = (x1 - x0 + 1 + 2 * MARGIN, y1 - y0 + 1 + 2 * MARGIN);
            let mut own = vec![false; bw * bh];
            let mut other = vec![false; bw * bh];
            for y in 0..bh {
                for x in 0..bw {
                    let o = owner[(by0 + y) * w + bx0 + x];
                    own[y * bw + x] = o == id;
                    other[y * bw + x] = o != 0 && o != id;
                }
            }
            let reach = dilate4(&own, bw, bh, 3);
            let block = dilate4(&other, bw, bh, 1);
            let mut int = vec![0f32; bw * bh];
            let mut alpha = vec![0f32; bw * bh];
            for y in 0..bh {
                for x in 0..bw {
                    let k = y * bw + x;
                    let v = raw.data[(by0 + y) * w + bx0 + x];
                    int[k] = v;
                    let mut a = if reach[k] && !block[k] {
                        ((v - bg) / span).clamp(0.0, 1.0)
                    } else {
                        0.0
                    };
                    if own[k] {
                        a = a.max(0.5);
                    }
                    alpha[k] = a;
                }
            }
            Some(Donor {
                w: bw,
                h: bh,
                int,
                alpha,
                d_px,
            })
        })
        .collect()
}

/// Bilinear resize (corner-aligned, as scipy.ndimage.zoom order 1), then a
/// rotation by k * 90 degrees and an optional horizontal flip.
fn transform(d: &Donor, s: f64, k: u64, flip: bool) -> (usize, usize, Vec<f32>, Vec<f32>) {
    let oh = ((d.h as f64 * s).round() as usize).max(1);
    let ow = ((d.w as f64 * s).round() as usize).max(1);
    let sample = |src: &[f32], y: f64, x: f64| -> f32 {
        let (y0, x0) = (y.floor() as usize, x.floor() as usize);
        let (y1, x1) = ((y0 + 1).min(d.h - 1), (x0 + 1).min(d.w - 1));
        let (fy, fx) = ((y - y0 as f64) as f32, (x - x0 as f64) as f32);
        let a = src[y0 * d.w + x0] * (1.0 - fx) + src[y0 * d.w + x1] * fx;
        let b = src[y1 * d.w + x0] * (1.0 - fx) + src[y1 * d.w + x1] * fx;
        a * (1.0 - fy) + b * fy
    };
    let sy = if oh > 1 {
        (d.h - 1) as f64 / (oh - 1) as f64
    } else {
        0.0
    };
    let sx = if ow > 1 {
        (d.w - 1) as f64 / (ow - 1) as f64
    } else {
        0.0
    };
    let mut int = vec![0f32; oh * ow];
    let mut alpha = vec![0f32; oh * ow];
    for y in 0..oh {
        for x in 0..ow {
            int[y * ow + x] = sample(&d.int, y as f64 * sy, x as f64 * sx);
            alpha[y * ow + x] = sample(&d.alpha, y as f64 * sy, x as f64 * sx).clamp(0.0, 1.0);
        }
    }
    // Rotate k times by 90 degrees (counter-clockwise), then flip.
    let (mut h, mut w) = (oh, ow);
    for _ in 0..(k % 4) {
        let (mut i2, mut a2) = (vec![0f32; w * h], vec![0f32; w * h]);
        for y in 0..h {
            for x in 0..w {
                let (ny, nx) = (w - 1 - x, y);
                i2[ny * h + nx] = int[y * w + x];
                a2[ny * h + nx] = alpha[y * w + x];
            }
        }
        int = i2;
        alpha = a2;
        std::mem::swap(&mut h, &mut w);
    }
    if flip {
        for y in 0..h {
            int[y * w..(y + 1) * w].reverse();
            alpha[y * w..(y + 1) * w].reverse();
        }
    }
    (h, w, int, alpha)
}

fn unif(rng: &mut Rng) -> f64 {
    (rng.next_u64() >> 11) as f64 / (1u64 << 53) as f64
}

struct Placed {
    y: f64,
    x: f64,
    d_px: f64,
    contact: bool,
}

/// Paste `n` spikes; target ECDs are log-uniform in `d_range_px`.
fn spike_image(
    raw: &GrayImage,
    detect: &[bool],
    donors: &[&Donor],
    rng: &mut Rng,
    n: usize,
    d_range_px: (f64, f64),
    f_contact: f64,
) -> (GrayImage, Vec<Placed>) {
    let (wi, hi) = (raw.w, raw.h);
    let mut img = raw.clone();
    let mut taken = vec![false; wi * hi];
    let mut out = Vec::new();
    let (l0, l1) = (d_range_px.0.ln(), d_range_px.1.ln());
    for _ in 0..n {
        // Mode and target size are drawn once per spike, so that placement
        // failures cannot make the size distribution depend on the mode.
        let contact = unif(rng) < f_contact;
        let dt = (l0 + (l1 - l0) * unif(rng)).exp();
        for _try in 0..300 {
            let d = donors[rng.below(donors.len())];
            let s = dt / d.d_px;
            if !(0.15..4.0).contains(&s) {
                continue;
            }
            let (h, w, int, alpha) = transform(d, s, rng.next_u64(), rng.next_u64() & 1 == 1);
            if h < 5 || w < 5 || h + 4 > hi || w + 4 > wi {
                continue;
            }
            let y = 2 + rng.below(hi - h - 3);
            let x = 2 + rng.below(wi - w - 3);
            let (mut area, mut ov, mut sy, mut sx) = (0usize, 0usize, 0.0, 0.0);
            let mut clash = false;
            let mut fg_in_box = false;
            for yy in 0..h {
                for xx in 0..w {
                    let j = (y + yy) * wi + x + xx;
                    clash |= taken[j];
                    fg_in_box |= detect[j];
                    if alpha[yy * w + xx] >= 0.5 {
                        area += 1;
                        ov += detect[j] as usize;
                        sy += yy as f64;
                        sx += xx as f64;
                    }
                }
            }
            if area < 12 || clash {
                continue;
            }
            let f = ov as f64 / area as f64;
            let ok = if contact {
                (OVERLAP.0..=OVERLAP.1).contains(&f)
            } else {
                !fg_in_box
            };
            if !ok {
                continue;
            }
            for yy in 0..h {
                for xx in 0..w {
                    let j = (y + yy) * wi + x + xx;
                    let a = alpha[yy * w + xx];
                    img.data[j] = a * int[yy * w + xx] + (1.0 - a) * img.data[j];
                }
            }
            let (ty0, tx0) = (y.saturating_sub(3), x.saturating_sub(3));
            for yy in ty0..(y + h + 3).min(hi) {
                for xx in tx0..(x + w + 3).min(wi) {
                    taken[yy * wi + xx] = true;
                }
            }
            out.push(Placed {
                y: y as f64 + sy / area as f64,
                x: x as f64 + sx / area as f64,
                d_px: 2.0 * (area as f64 / std::f64::consts::PI).sqrt(),
                contact,
            });
            break;
        }
    }
    (img, out)
}

/// Spike one image once and check recovery.
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_round(
    raw: &GrayImage,
    detect: &[bool],
    donors: &[&Donor],
    p: &Params,
    bright: bool,
    px_nm: f64,
    d_range_px: (f64, f64),
    f_contact: f64,
    seed: u64,
) -> Vec<Outcome> {
    if donors.is_empty() || !(d_range_px.1 > d_range_px.0) {
        return Vec::new();
    }
    let mut rng = Rng::new(seed);
    let (img, placed) = spike_image(
        raw,
        detect,
        donors,
        &mut rng,
        p.spikes_per_image,
        d_range_px,
        f_contact,
    );
    let parts: Vec<_> = nominal_particles(&img, p, bright)
        .into_iter()
        .filter(|q| isolated(q, p.aggregate_solidity, p.fragment_ratio))
        .collect();
    placed
        .iter()
        .map(|s| {
            let r = 0.5 * s.d_px;
            let tol = (0.35 * r).max(1.5);
            let recovered = parts.iter().any(|q| {
                (q.cx - s.x).hypot(q.cy - s.y) <= tol && (q.ecd_px / s.d_px - 1.0).abs() <= 0.30
            });
            Outcome {
                d_true_nm: s.d_px * px_nm,
                recovered,
                contact: s.contact,
            }
        })
        .collect()
}

/// Logistic regression p = 1 / (1 + exp(-(a + b ln D))) by Newton steps with
/// a small ridge. Returns (a, b, standard error of b).
pub(crate) fn fit_logistic(d: &[f64], y: &[bool]) -> (f64, f64, f64) {
    let l2 = 1e-3;
    // ln D is centred so that the ridge acts on a unit-free intercept: the
    // fit (and every number derived from it) does not depend on whether
    // sizes are in nm, um or px.
    let xbar = if d.is_empty() {
        0.0
    } else {
        d.iter().map(|v| v.ln()).sum::<f64>() / d.len() as f64
    };
    let (mut a, mut b) = (0.0, 0.0);
    let mut cov = [[0.0; 2]; 2];
    for _ in 0..100 {
        let (mut g0, mut g1, mut h00, mut h01, mut h11) = (-l2 * a, -l2 * b, l2, 0.0, l2);
        for (&di, &yi) in d.iter().zip(y) {
            let x = di.ln() - xbar;
            let p = 1.0 / (1.0 + (-(a + b * x)).exp());
            let r = yi as u8 as f64 - p;
            let wt = p * (1.0 - p);
            g0 += r;
            g1 += r * x;
            h00 += wt;
            h01 += wt * x;
            h11 += wt * x * x;
        }
        let det = h00 * h11 - h01 * h01;
        if !(det.abs() > 1e-300) {
            break;
        }
        cov = [[h11 / det, -h01 / det], [-h01 / det, h00 / det]];
        let (s0, s1) = (
            cov[0][0] * g0 + cov[0][1] * g1,
            cov[1][0] * g0 + cov[1][1] * g1,
        );
        a += s0;
        b += s1;
        if s0.abs().max(s1.abs()) < 1e-9 {
            break;
        }
    }
    (a - b * xbar, b, cov[1][1].max(0.0).sqrt())
}

fn sigmoid(a: f64, b: f64, d: f64) -> f64 {
    1.0 / (1.0 + (-(a + b * d.ln())).exp())
}

/// Capture model: p(D) = f p_contact(D) + (1 - f) p_isolated(D), each a
/// logistic in ln D fitted to the spikes placed in that mode.
#[derive(Clone, Copy)]
pub(crate) struct Capture {
    pub f: f64,
    pub contact: (f64, f64, f64),
    pub isolated: Option<(f64, f64, f64)>,
}

impl Capture {
    pub fn p(&self, d: f64) -> f64 {
        let pc = sigmoid(self.contact.0, self.contact.1, d);
        match self.isolated {
            Some((a, b, _)) => self.f * pc + (1.0 - self.f) * sigmoid(a, b, d),
            None => pc,
        }
    }
}

/// Fit the capture model; None when there are too few spikes in contact.
pub(crate) fn fit_capture(out: &[&Outcome], f: f64) -> Option<Capture> {
    let split = |c: bool| -> (Vec<f64>, Vec<bool>) {
        out.iter()
            .filter(|o| o.contact == c)
            .map(|o| (o.d_true_nm, o.recovered))
            .unzip()
    };
    let (dc, yc) = split(true);
    let (di, yi) = split(false);
    let f = f.clamp(0.0, 1.0);
    // Neither mode has enough spikes for a fit: no capture model (a flat
    // default would wrongly report "no selection").
    if dc.len() < 20 && di.len() < 20 {
        return None;
    }
    let contact = if dc.len() >= 20 {
        fit_logistic(&dc, &yc)
    } else if f > 0.05 {
        return None;
    } else {
        (0.0, 0.0, 0.0)
    };
    let isolated = (di.len() >= 20).then(|| fit_logistic(&di, &yi));
    let f = if isolated.is_none() {
        1.0
    } else if dc.len() < 20 {
        0.0
    } else {
        f
    };
    Some(Capture {
        f,
        contact,
        isolated,
    })
}

/// Inverse-probability-weighted mean with p floored at P_FLOOR.
pub(crate) fn ipw_mean(c: &Capture, d: &[f64]) -> (f64, f64) {
    if d.is_empty() {
        return (f64::NAN, 0.0);
    }
    let w: Vec<f64> = d.iter().map(|&x| 1.0 / c.p(x).max(P_FLOOR)).collect();
    let sw: f64 = w.iter().sum();
    let sw2: f64 = w.iter().map(|x| x * x).sum();
    let m = w.iter().zip(d).map(|(w, d)| w * d).sum::<f64>() / sw;
    (m, sw * sw / sw2)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn outcomes(n: usize, contact: bool, p_of: impl Fn(f64) -> f64, seed: u64) -> Vec<Outcome> {
        let mut rng = Rng::new(seed);
        (0..n)
            .map(|_| {
                let d = (10f64.ln() + (100f64.ln() - 10f64.ln()) * unif(&mut rng)).exp();
                Outcome {
                    d_true_nm: d,
                    recovered: unif(&mut rng) < p_of(d),
                    contact,
                }
            })
            .collect()
    }

    #[test]
    fn logistic_recovers_slope() {
        // p = sigmoid(-6 + 2 ln D)
        let o = outcomes(4000, false, |d| sigmoid(-6.0, 2.0, d), 1);
        let (d, y): (Vec<f64>, Vec<bool>) = o.iter().map(|o| (o.d_true_nm, o.recovered)).unzip();
        let (a, b, se) = fit_logistic(&d, &y);
        assert!((b - 2.0).abs() < 4.0 * se, "b = {b} ± {se}");
        assert!((a + 6.0).abs() < 1.5, "a = {a}");
    }

    #[test]
    fn flat_capture_gives_unit_ratio_and_unbiased_ipw() {
        let o = outcomes(600, false, |_| 0.7, 2);
        let r: Vec<&Outcome> = o.iter().collect();
        let c = fit_capture(&r, 0.0).unwrap();
        let ratio = c.p(80.0) / c.p(20.0);
        assert!((ratio - 1.0).abs() < 0.25, "ratio {ratio}");
        let d = [20.0, 40.0, 60.0, 80.0];
        let (m, _) = ipw_mean(&c, &d);
        assert!((m - 50.0).abs() < 3.0, "ipw mean {m}");
    }

    #[test]
    fn too_few_spikes_give_no_model() {
        let mut o = outcomes(15, true, |_| 0.5, 3);
        o.extend(outcomes(15, false, |_| 0.5, 4));
        let r: Vec<&Outcome> = o.iter().collect();
        assert!(fit_capture(&r, 0.02).is_none());
    }

    #[test]
    fn rotation_and_flip_keep_alpha_mass() {
        let d = Donor {
            w: 7,
            h: 5,
            int: (0..35).map(|i| i as f32).collect(),
            alpha: (0..35).map(|i| (i % 3) as f32 / 2.0).collect(),
            d_px: 5.0,
        };
        let base: f32 = transform(&d, 1.0, 0, false).3.iter().sum();
        for k in 0..4 {
            for flip in [false, true] {
                let (h, w, _, a) = transform(&d, 1.0, k, flip);
                assert_eq!(h * w, 35);
                assert_eq!(if k % 2 == 1 { (h, w) } else { (w, h) }, (7, 5));
                assert!((a.iter().sum::<f32>() - base).abs() < 1e-4);
            }
        }
    }
}
