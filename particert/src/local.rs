//! Local edge criterion (per-particle threshold), in the spirit of the
//! local 50 % threshold used in SEM dimensional metrology.
//!
//! Each detected particle gets its own background level (median of
//! non-particle pixels around it) and its own particle level (95th
//! percentile inside it). The contour is then grown from the particle's
//! brightest pixel at `bg + f (peak - bg)` for every edge fraction `f`,
//! without entering other particles. This removes the bias of a single
//! global threshold for small/blurred particles and for uneven illumination.

use crate::image_io::GrayImage;
use crate::measure::{measure_region, Particle};

fn quantile(mut v: Vec<f32>, q: f64) -> f32 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let pos = q * (v.len() - 1) as f64;
    let (lo, hi) = (pos.floor() as usize, pos.ceil() as usize);
    v[lo] + (v[hi] - v[lo]) * (pos - lo as f64) as f32
}

pub struct LocalResult {
    /// One entry per edge fraction; None when the contour leaked into the
    /// background (threshold not separable locally).
    pub per_fraction: Vec<Option<Particle>>,
    /// Pixel indices of the contour at the middle fraction.
    pub nominal_pixels: Option<Vec<usize>>,
    pub bg: f32,
    pub peak: f32,
}

#[allow(clippy::too_many_arguments)]
pub fn local_sweep(
    img: &GrayImage,
    labels: &[u32],
    lab: u32,
    pix: &[usize],
    bright: bool,
    fracs: &[f64],
    global_bg: f32,
    clip_px: Option<usize>,
) -> LocalResult {
    let (w, h) = (img.w, img.h);
    let (mut x0, mut y0, mut x1, mut y1) = (usize::MAX, usize::MAX, 0, 0);
    for &i in pix {
        let (x, y) = (i % w, i / w);
        x0 = x0.min(x);
        y0 = y0.min(y);
        x1 = x1.max(x);
        y1 = y1.max(y);
    }
    let r = (pix.len() as f64 / std::f64::consts::PI).sqrt();
    let m = (r.ceil() as usize).max(4) + 2;
    let (bx0, by0) = (x0.saturating_sub(m), y0.saturating_sub(m));
    let (bx1, by1) = ((x1 + m).min(w - 1), (y1 + m).min(h - 1));
    let bw = bx1 - bx0 + 1;

    // Particle level: median of the core (pixels within half the equivalent
    // radius of the centroid) — a noise-unbiased plateau estimate.
    let (cx, cy) = pix.iter().fold((0.0, 0.0), |(a, b), &i| {
        (a + (i % w) as f64, b + (i / w) as f64)
    });
    let (cx, cy) = (cx / pix.len() as f64, cy / pix.len() as f64);
    let mut by_dist: Vec<(f64, usize)> = pix
        .iter()
        .map(|&i| {
            (
                ((i % w) as f64 - cx).powi(2) + ((i / w) as f64 - cy).powi(2),
                i,
            )
        })
        .collect();
    by_dist.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
    let core_r2 = (0.5 * r).powi(2);
    let n_core = by_dist
        .iter()
        .take_while(|d| d.0 <= core_r2)
        .count()
        .max(5)
        .min(pix.len());
    let core: Vec<f32> = by_dist[..n_core].iter().map(|d| img.data[d.1]).collect();
    let peak = quantile(core, 0.5);

    // Background level: non-particle pixels in a ring away from the blur halo.
    let half = m / 2;
    let (ix0, iy0, ix1, iy1) = (
        x0.saturating_sub(half),
        y0.saturating_sub(half),
        x1 + half,
        y1 + half,
    );
    let mut bgv = Vec::new();
    for y in by0..=by1 {
        for x in bx0..=bx1 {
            let j = y * w + x;
            let near = x >= ix0 && x <= ix1 && y >= iy0 && y <= iy1;
            if labels[j] == 0 && !near {
                bgv.push(img.data[j]);
            }
        }
    }
    let bg = if bgv.len() >= 8 {
        quantile(bgv, 0.5)
    } else {
        global_bg
    };
    let seed = *pix
        .iter()
        .max_by(|&&a, &&b| {
            let (va, vb) = (img.data[a], img.data[b]);
            if bright {
                va.partial_cmp(&vb).unwrap()
            } else {
                vb.partial_cmp(&va).unwrap()
            }
        })
        .unwrap();

    let in_box = |x: usize, y: usize| x >= bx0 && x <= bx1 && y >= by0 && y <= by1;
    // Optional clip: growth limited to the given particle dilated by k px
    // (external segmentations, where thin background lines separate
    // touching particles and would otherwise let the contour run away).
    let allowed: Option<Vec<bool>> = clip_px.map(|k| {
        let bh = by1 - by0 + 1;
        let mut a = vec![false; bw * bh];
        for &i in pix {
            a[(i / w - by0) * bw + (i % w - bx0)] = true;
        }
        for _ in 0..k {
            let prev = a.clone();
            for y in 0..bh {
                for x in 0..bw {
                    if prev[y * bw + x] {
                        continue;
                    }
                    let hit = (y.saturating_sub(1)..=(y + 1).min(bh - 1)).any(|yy| {
                        (x.saturating_sub(1)..=(x + 1).min(bw - 1)).any(|xx| prev[yy * bw + xx])
                    });
                    if hit {
                        a[y * bw + x] = true;
                    }
                }
            }
        }
        a
    });
    let results: Vec<Option<(Particle, Vec<usize>)>> = fracs
        .iter()
        .map(|&f| {
            let thr = bg + f as f32 * (peak - bg);
            let pass = |v: f32| if bright { v >= thr } else { v <= thr };
            if !pass(img.data[seed]) || (peak - bg).abs() < f32::EPSILON {
                return None;
            }
            let mut mask = vec![false; bw * (by1 - by0 + 1)];
            let idx = |x: usize, y: usize| (y - by0) * bw + (x - bx0);
            let mut list = vec![seed];
            let mut stack = vec![seed];
            mask[idx(seed % w, seed / w)] = true;
            while let Some(i) = stack.pop() {
                let (x, y) = ((i % w) as i64, (i / w) as i64);
                for dy in -1..=1i64 {
                    for dx in -1..=1i64 {
                        let (nx, ny) = (x + dx, y + dy);
                        if (dx == 0 && dy == 0)
                            || nx < 0
                            || ny < 0
                            || nx >= w as i64
                            || ny >= h as i64
                        {
                            continue;
                        }
                        let (nx, ny) = (nx as usize, ny as usize);
                        let j = ny * w + nx;
                        if !(labels[j] == 0 || labels[j] == lab) || !pass(img.data[j]) {
                            continue;
                        }
                        if let Some(a) = &allowed {
                            if !in_box(nx, ny) || !a[(ny - by0) * bw + (nx - bx0)] {
                                continue;
                            }
                        }
                        if !in_box(nx, ny) {
                            return None; // leaked beyond the local window
                        }
                        let k = idx(nx, ny);
                        if !mask[k] {
                            mask[k] = true;
                            list.push(j);
                            stack.push(j);
                        }
                    }
                }
            }
            let q = measure_region(&list, w, h, lab, |j| {
                let (x, y) = (j % w, j / w);
                in_box(x, y) && mask[idx(x, y)]
            });
            Some((q, list))
        })
        .collect();
    let nominal_pixels = results[fracs.len() / 2].as_ref().map(|r| r.1.clone());
    let per_fraction = results.into_iter().map(|r| r.map(|r| r.0)).collect();
    LocalResult {
        per_fraction,
        nominal_pixels,
        bg,
        peak,
    }
}
