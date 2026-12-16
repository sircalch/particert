//! Small particles on a textured support film (TEM on amorphous carbon,
//! SEM on a rough substrate): the support is thicker in some places than in
//! others (slowly varying background) and grainy (texture that a global
//! two-class threshold splits into "particles" and "background").
//!
//! Two steps, the same idea as for AFM heights:
//! 1. the slowly varying background is estimated from block medians with
//!    the particles masked out and subtracted;
//! 2. particles are what stands clearly out of the support's own noise:
//!    beyond median ± 4 robust standard deviations (MAD).
//!
//! Used when the user says so (`--support`), and automatically when the
//! ordinary analysis leaves most of the foreground in unresolved aggregates
//! and this one does not (see analysis.rs).

use crate::image_io::GrayImage;

/// Robust spread multiplier: particles stand beyond this many robust SDs.
pub const SUPPORT_K: f32 = 4.0;

fn median(v: &mut [f32]) -> f32 {
    if v.is_empty() {
        return f32::NAN;
    }
    let m = v.len() / 2;
    *v.select_nth_unstable_by(m, |a, b| a.partial_cmp(b).unwrap())
        .1
}

/// (median, robust SD) of the values where `use_px` is true (all if None).
pub fn robust(d: &[f32], use_px: Option<&[bool]>) -> (f32, f32) {
    let mut v: Vec<f32> = match use_px {
        Some(m) => d
            .iter()
            .zip(m)
            .filter(|(_, &u)| u)
            .map(|(&x, _)| x)
            .collect(),
        None => d.to_vec(),
    };
    if v.len() < 16 {
        v = d.to_vec();
    }
    let m = median(&mut v);
    let mut dev: Vec<f32> = v.iter().map(|x| (x - m).abs()).collect();
    (m, 1.4826 * median(&mut dev))
}

/// Detection threshold beyond the support's noise (k robust SDs), on the
/// particle side.
pub fn threshold(d: &[f32], bright: bool, k: f32) -> f32 {
    let (m, s) = robust(d, None);
    if bright {
        m + k * s
    } else {
        m - k * s
    }
}

/// Particle side: the side with more pixels beyond median ± k robust SD
/// (particles make a heavy tail on their side; noise is symmetric).
pub fn polarity(d: &[f32]) -> bool {
    let (m, s) = robust(d, None);
    let hi = d.iter().filter(|&&v| v > m + SUPPORT_K * s).count();
    let lo = d.iter().filter(|&&v| v < m - SUPPORT_K * s).count();
    hi >= lo
}

/// Background map from block medians (blocks of `b` px on a grid of step
/// b/2) of the pixels where `bgmask` is true, bilinearly interpolated.
fn background(d: &[f32], w: usize, h: usize, bgmask: &[bool], b: usize) -> Vec<f32> {
    let step = (b / 2).max(1);
    let nx = w.div_ceil(step);
    let ny = h.div_ceil(step);
    let global = robust(d, Some(bgmask)).0;
    let mut grid = vec![global; nx * ny];
    for gy in 0..ny {
        for gx in 0..nx {
            let (cx, cy) = (gx * step + step / 2, gy * step + step / 2);
            let (x0, x1) = (cx.saturating_sub(b / 2), (cx + b / 2).min(w));
            let (y0, y1) = (cy.saturating_sub(b / 2), (cy + b / 2).min(h));
            let mut v = Vec::with_capacity((x1 - x0) * (y1 - y0));
            for y in y0..y1 {
                for x in x0..x1 {
                    if bgmask[y * w + x] {
                        v.push(d[y * w + x]);
                    }
                }
            }
            // Blocks mostly covered by particles keep the global level.
            if v.len() * 4 >= (x1 - x0) * (y1 - y0) {
                grid[gy * nx + gx] = median(&mut v);
            }
        }
    }
    // Node positions: the centre of each (edge-clipped) block; piecewise
    // linear between nodes, extrapolated linearly beyond the outer ones.
    let centre = |g: usize, n: usize| {
        let c = g * step + step / 2;
        (c.saturating_sub(b / 2) + (c + b / 2).min(n)) as f32 / 2.0
    };
    let xs: Vec<f32> = (0..nx).map(|g| centre(g, w)).collect();
    let ys: Vec<f32> = (0..ny).map(|g| centre(g, h)).collect();
    let seg = |pos: &[f32], v: f32| -> (usize, usize, f32) {
        if pos.len() == 1 {
            return (0, 0, 0.0);
        }
        let mut i = 0;
        while i + 2 < pos.len() && v > pos[i + 1] {
            i += 1;
        }
        let t = (v - pos[i]) / (pos[i + 1] - pos[i]).max(1e-6);
        (i, i + 1, t)
    };
    let mut out = vec![0.0f32; w * h];
    for y in 0..h {
        let (gy0, gy1, ty) = seg(&ys, y as f32);
        for x in 0..w {
            let (gx0, gx1, tx) = seg(&xs, x as f32);
            let a = grid[gy0 * nx + gx0] * (1.0 - tx) + grid[gy0 * nx + gx1] * tx;
            let c = grid[gy1 * nx + gx0] * (1.0 - tx) + grid[gy1 * nx + gx1] * tx;
            out[y * w + x] = a * (1.0 - ty) + c * ty;
        }
    }
    out
}

/// Flatten the support in place: subtract the slowly varying background
/// (blocks of 1/8 of the short side, at least 64 px), estimated with the
/// particles (beyond 4 robust SD on the smoothed image, dilated by 3 px)
/// masked out; three passes. Returns the particle polarity used (given, or
/// found from the tails). The mean level is kept.
pub fn flatten(img: &mut GrayImage, force: Option<bool>) -> bool {
    let (w, h) = (img.w, img.h);
    let b = (w.min(h) / 8).max(64).min(w.min(h));
    let orig = img.data.clone();
    let smooth = crate::segment::gaussian_blur(img, 2.0);
    let mut bgmask = vec![true; w * h];
    let mut sm = smooth.data.clone();
    let mut bright = force.unwrap_or_else(|| polarity(&sm));
    for _pass in 0..3 {
        let bgmap = background(&smooth.data, w, h, &bgmask, b);
        let level = robust(&smooth.data, Some(&bgmask)).0;
        sm = smooth
            .data
            .iter()
            .zip(&bgmap)
            .map(|(v, g)| v - g + level)
            .collect();
        if force.is_none() {
            bright = polarity(&sm);
        }
        let t = threshold(&sm, bright, SUPPORT_K);
        let mut next = vec![true; w * h];
        for (i, &v) in sm.iter().enumerate() {
            if (bright && v > t) || (!bright && v < t) {
                let (x, y) = (i % w, i / w);
                for yy in y.saturating_sub(3)..(y + 4).min(h) {
                    for xx in x.saturating_sub(3)..(x + 4).min(w) {
                        next[yy * w + xx] = false;
                    }
                }
            }
        }
        if next.iter().filter(|&&v| v).count() < w * h / 4 {
            break;
        }
        bgmask = next;
    }
    let bgmap = background(&smooth.data, w, h, &bgmask, b);
    let level = robust(&smooth.data, Some(&bgmask)).0;
    img.data = orig
        .iter()
        .zip(&bgmap)
        .map(|(v, g)| v - g + level)
        .collect();
    bright
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Dark discs on a ramp with grainy noise: after flattening, the support
    /// is level and the discs stand out beyond the support's noise.
    #[test]
    fn flatten_ramp_and_threshold() {
        let (w, h) = (256usize, 256usize);
        let mut s: u64 = 7;
        let mut rnd = || {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((s >> 33) as f32 / (1u64 << 31) as f32) - 0.5
        };
        let centres = [(60.0, 60.0), (190.0, 70.0), (120.0, 180.0), (200.0, 200.0)];
        let data: Vec<f32> = (0..w * h)
            .map(|i| {
                let (x, y) = ((i % w) as f32, (i / w) as f32);
                let mut v = 100.0 + 0.4 * x + 10.0 * rnd();
                for (cx, cy) in centres {
                    if (x - cx).powi(2) + (y - cy).powi(2) < 100.0 {
                        v -= 40.0;
                    }
                }
                v
            })
            .collect();
        let mut img = GrayImage { w, h, data };
        let bright = flatten(&mut img, None);
        assert!(!bright, "dark particles");
        // Level support: left and right strips agree within the noise.
        let strip = |x0: usize| {
            let mut v: Vec<f32> = (0..h)
                .flat_map(|y| (x0..x0 + 20).map(move |x| (x, y)))
                .filter(|&(x, y)| {
                    centres
                        .iter()
                        .all(|&(cx, cy)| (x as f32 - cx).powi(2) + (y as f32 - cy).powi(2) > 400.0)
                })
                .map(|(x, y)| img.data[y * w + x])
                .collect();
            median(&mut v)
        };
        assert!(
            (strip(5) - strip(230)).abs() < 4.0,
            "{} vs {}",
            strip(5),
            strip(230)
        );
        let sm = crate::segment::gaussian_blur(&img, 2.0);
        let t = threshold(&sm.data, false, SUPPORT_K);
        for (cx, cy) in centres {
            let i = cy as usize * w + cx as usize;
            assert!(sm.data[i] < t, "disc at {cx},{cy} found");
        }
    }

    /// Manual support-film analysis: the threshold term is in the budget,
    /// the parameters record it, and the mean stays near the truth.
    #[test]
    fn support_analysis_has_threshold_term() {
        use crate::testutil::{tmpdir, write, Scene};
        let d = tmpdir("support");
        let s = Scene {
            w: 320,
            h: 320,
            r: 8.0,
            n: 40,
            bright: false,
            noise: 30.0,
            seed: 5,
            ..Scene::default()
        };
        let (path, radii) = write(&d, "s.tif", &s);
        let p = crate::params::Params {
            pixel_size_nm: Some(1.0),
            support: true,
            bootstrap: 100,
            selection_test: false,
            ..Default::default()
        };
        let a = crate::analysis::analyze_paths(&[path], &p).unwrap();
        let c = &a.certificate;
        assert_eq!(c["parameters"]["support_film"], "on");
        let terms = c["uncertainty_budget"].as_array().unwrap();
        assert!(terms.iter().any(|t| t["source"] == "support_threshold"));
        let truth = radii.iter().map(|r| 2.0 * r).sum::<f64>() / radii.len() as f64;
        let m = c["result"]["mean_ecd_nm"].as_f64().unwrap();
        assert!((m - truth).abs() / truth < 0.15, "{m} vs {truth}");
        let _ = std::fs::remove_dir_all(&d);
    }
}
