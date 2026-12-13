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

/// Rose criterion (Rose 1948): an object is detectable when its contrast
/// over the background noise, times the square root of its area in pixels,
/// is at least 5.
pub const ROSE_K: f64 = 5.0;

pub struct LocalResult {
    /// One entry per edge fraction; None when the contour leaked into the
    /// background (threshold not separable locally).
    pub per_fraction: Vec<Option<Particle>>,
    /// Pixel indices of the contour at the middle fraction.
    pub nominal_pixels: Option<Vec<usize>>,
    pub bg: f32,
    pub peak: f32,
    /// |peak - bg| / sigma_bg * sqrt(area): the Rose detectability of the
    /// object (sigma_bg: robust SD of the surrounding background; infinite
    /// when the background is noiseless).
    pub rose: f64,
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
    let (bg, sigma_bg) = if bgv.len() >= 8 {
        let med = quantile(bgv.clone(), 0.5);
        let mad = quantile(bgv.iter().map(|v| (v - med).abs()).collect(), 0.5);
        (med, 1.4826 * mad as f64)
    } else {
        (global_bg, 0.0)
    };
    let rose = if sigma_bg > 0.0 {
        (peak - bg).abs() as f64 / sigma_bg * (pix.len() as f64).sqrt()
    } else {
        f64::INFINITY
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
            // Fill holes: background pixels of the window that cannot be
            // reached from the window's border without crossing the
            // particle (shaded or textured interiors). ECD is the projected
            // area, holes included.
            let bh = by1 - by0 + 1;
            let mut outside = vec![false; bw * bh];
            let mut st: Vec<usize> = (0..bw * bh)
                .filter(|&k| {
                    let (x, y) = (k % bw, k / bw);
                    (x == 0 || y == 0 || x == bw - 1 || y == bh - 1) && !mask[k]
                })
                .collect();
            for &k in &st {
                outside[k] = true;
            }
            while let Some(k) = st.pop() {
                let (x, y) = (k % bw, k / bw);
                let mut go = |nk: usize| {
                    if !mask[nk] && !outside[nk] {
                        outside[nk] = true;
                        st.push(nk);
                    }
                };
                if x > 0 {
                    go(k - 1);
                }
                if x + 1 < bw {
                    go(k + 1);
                }
                if y > 0 {
                    go(k - bw);
                }
                if y + 1 < bh {
                    go(k + bw);
                }
            }
            for k in 0..bw * bh {
                if !mask[k] && !outside[k] {
                    let j = (by0 + k / bw) * w + bx0 + k % bw;
                    if labels[j] == 0 || labels[j] == lab {
                        mask[k] = true;
                        list.push(j);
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
        rose,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::segment::{label, mask};

    #[test]
    fn hollow_particle_is_measured_with_its_hole() {
        // Bright annulus (r 6..14 px) with a dark centre at background level.
        let (w, h) = (80, 80);
        let data: Vec<f32> = (0..w * h)
            .map(|i| {
                let d = (((i % w) as f64 - 40.0).powi(2) + ((i / w) as f64 - 40.0).powi(2)).sqrt();
                if (6.0..=14.0).contains(&d) {
                    200.0
                } else {
                    20.0
                }
            })
            .collect();
        let img = GrayImage { w, h, data };
        let (lab, n) = label(&mask(&img.data, 110.0, true), w, h);
        assert_eq!(n, 1);
        let pix: Vec<usize> = (0..w * h).filter(|&i| lab[i] == 1).collect();
        let r = local_sweep(&img, &lab, 1, &pix, true, &[0.5], 20.0, None);
        let q = r.per_fraction[0].as_ref().unwrap();
        let disk = std::f64::consts::PI * 14.0 * 14.0;
        assert!(
            (q.area_px as f64 - disk).abs() / disk < 0.05,
            "area {} vs {disk}",
            q.area_px
        );
    }
}

#[cfg(test)]
mod rose_tests {
    use super::*;
    use crate::segment::label;

    fn noisy(contrast: f32, r: f64, seed: u64) -> (GrayImage, Vec<u32>, Vec<usize>) {
        let (w, h) = (64, 64);
        let mut rng = crate::stats::Rng::new(seed);
        let data: Vec<f32> = (0..w * h)
            .map(|i| {
                let d = (((i % w) as f64 - 32.0).powi(2) + ((i / w) as f64 - 32.0).powi(2)).sqrt();
                let n = ((rng.next_u64() >> 40) as f32 / (1u64 << 24) as f32 - 0.5) * 2.0 * 17.3;
                100.0 + n + if d <= r { contrast } else { 0.0 }
            })
            .collect();
        let core: Vec<bool> = (0..w * h)
            .map(|i| {
                (((i % w) as f64 - 32.0).powi(2) + ((i / w) as f64 - 32.0).powi(2)).sqrt() <= r
            })
            .collect();
        let (lab, _) = label(&core, w, h);
        let pix = (0..w * h).filter(|&i| lab[i] == 1).collect();
        (GrayImage { w, h, data }, lab, pix)
    }

    #[test]
    fn rose_separates_particles_from_noise() {
        // Noise SD 10 (uniform ±17.3). A 10 px radius particle with
        // contrast 30 has Rose ~ 3 x 17.7 = 53; a 2 px speck at contrast 3
        // has Rose ~ 0.3 x 3.5 ~ 1.
        let (img, lab, pix) = noisy(30.0, 10.0, 1);
        assert!(local_sweep(&img, &lab, 1, &pix, true, &[0.5], 100.0, None).rose > 20.0);
        let (img, lab, pix) = noisy(3.0, 2.0, 2);
        assert!(local_sweep(&img, &lab, 1, &pix, true, &[0.5], 100.0, None).rose < ROSE_K);
    }
}
