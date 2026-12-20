//! Fibre mode: diameters of fibres (electrospun mats, nanowires, filaments).
//!
//! Centrelines are the ridges of the image (Hessian of the Gaussian-smoothed
//! image over scales 1-16 px, scale-normalised; non-maximum suppression
//! across the ridge and hysteresis), so that a fibre lying on another one is
//! still found; they are thinned to one pixel (Zhang–Suen). Junctions split
//! the centreline into segments; each segment long enough is one fibre piece. Along it, every
//! ~radius, the grey profile across the fibre is read (bilinear, 0.25 px
//! steps) and the width is taken where the profile crosses a fraction of
//! the local contrast (peak to the minimum on each side), the same 50 %
//! edge convention as for particles. Profiles near junctions and segment
//! ends, with a weak or one-sided contrast (fibres lying on each other),
//! are rejected; the fibre's diameter is the median of its valid profiles.
//!
//! Thin fibres: blur widens the 50 % width of a fibre narrower than a few
//! blur widths. The blur is estimated from the wide fibres (the 25-75 %
//! edge distance of a blurred step is 1.349 x 2 sigma across a fibre) and
//! each width is corrected with the box-convolved-with-Gaussian model.

use crate::image_io::GrayImage;
use crate::segment::{gaussian_blur, levels, otsu};

/// Fibre pieces shorter than this many pixels, or than 3 diameters, are
/// not measured (spurs of the thinning, knots).
pub const MIN_SEGMENT_PX: usize = 8;
/// A dip deeper than this fraction of the edge contrast between two maxima
/// inside the 50 % width marks two fibres side by side (profile rejected).
pub const DIP_FRACTION: f64 = 0.15;
/// A piece whose profile widths spread (IQR) by more than this fraction of
/// their median is two fibres joining or parting (not measured).
pub const MAX_WIDTH_SPREAD: f64 = 0.3;
/// A fibre needs at least this many valid profiles.
pub const MIN_PROFILES: usize = 3;
/// A profile is valid when the contrast on both sides is at least this
/// fraction of the image's foreground-background contrast (and 4 noise
/// SDs)...
pub const MIN_SIDE_CONTRAST: f64 = 0.15;
/// Ridge scales (Gaussian sigma, px): a bar of width w responds most at
/// sigma = w / 2.
const SCALES: [f32; 9] = [1.0, 1.4, 2.0, 2.8, 4.0, 5.6, 8.0, 11.0, 16.0];
/// Hysteresis on the scale-normalised ridge strength, as fractions of the
/// image's foreground-background contrast.
const RIDGE_HIGH: f64 = 0.12;
const RIDGE_LOW: f64 = 0.06;
/// ...and the weaker side has at least this fraction of the stronger one.
pub const MIN_SIDE_RATIO: f64 = 0.5;

/// One measured fibre piece. Widths in px, at the edge fractions given to
/// `measure` (nominal first), before the blur correction.
#[derive(Clone, Debug)]
pub struct Fibre {
    pub cx: f64,
    pub cy: f64,
    pub length_px: usize,
    pub n_profiles: usize,
    pub widths: Vec<f64>,
    /// 25 % and 75 % widths (blur estimate).
    pub w25: f64,
    pub w75: f64,
}

pub struct FibreImage {
    pub fibres: Vec<Fibre>,
    pub bright: bool,
    pub otsu: f32,
    pub level_bg: f32,
    pub level_fg: f32,
    /// Foreground fraction and centreline pixels.
    pub fg_fraction: f64,
    pub centreline_px: usize,
    /// Segments long enough to measure, and those without enough valid
    /// profiles.
    pub n_segments: usize,
    pub n_rejected: usize,
    /// Centreline mask (for the overlay).
    pub centreline: Vec<bool>,
}

/// Zhang–Suen thinning of a binary mask (8-connected one-pixel lines).
pub fn thin(mask: &[bool], w: usize, h: usize) -> Vec<bool> {
    let mut m = mask.to_vec();
    if w < 3 || h < 3 {
        return m;
    }
    for x in 0..w {
        m[x] = false;
        m[(h - 1) * w + x] = false;
    }
    for y in 0..h {
        m[y * w] = false;
        m[y * w + w - 1] = false;
    }
    let mut del = Vec::new();
    loop {
        let mut changed = false;
        for pass in 0..2 {
            del.clear();
            for y in 1..h - 1 {
                for x in 1..w - 1 {
                    let i = y * w + x;
                    if !m[i] {
                        continue;
                    }
                    // P2..P9 clockwise from north.
                    let p = [
                        m[i - w],
                        m[i - w + 1],
                        m[i + 1],
                        m[i + w + 1],
                        m[i + w],
                        m[i + w - 1],
                        m[i - 1],
                        m[i - w - 1],
                    ];
                    let b = p.iter().filter(|&&v| v).count();
                    if !(2..=6).contains(&b) {
                        continue;
                    }
                    let a = (0..8).filter(|&k| !p[k] && p[(k + 1) % 8]).count();
                    if a != 1 {
                        continue;
                    }
                    let (c1, c2) = if pass == 0 {
                        (p[0] && p[2] && p[4], p[2] && p[4] && p[6])
                    } else {
                        (p[0] && p[2] && p[6], p[0] && p[4] && p[6])
                    };
                    if !c1 && !c2 {
                        del.push(i);
                    }
                }
            }
            for &i in &del {
                m[i] = false;
            }
            changed |= !del.is_empty();
        }
        if !changed {
            break;
        }
    }
    m
}

const N8: [(i64, i64); 8] = [
    (-1, -1),
    (0, -1),
    (1, -1),
    (-1, 0),
    (1, 0),
    (-1, 1),
    (0, 1),
    (1, 1),
];

fn neighbours(i: usize, w: usize, h: usize) -> impl Iterator<Item = usize> {
    let (x, y) = ((i % w) as i64, (i / w) as i64);
    N8.iter().filter_map(move |&(dx, dy)| {
        let (a, b) = (x + dx, y + dy);
        (a >= 0 && b >= 0 && (a as usize) < w && (b as usize) < h)
            .then(|| b as usize * w + a as usize)
    })
}

fn bilinear(img: &GrayImage, x: f64, y: f64) -> Option<f64> {
    if !(x >= 0.0 && y >= 0.0 && x <= (img.w - 1) as f64 && y <= (img.h - 1) as f64) {
        return None;
    }
    let (x0, y0) = (x.floor() as usize, y.floor() as usize);
    let (x1, y1) = ((x0 + 1).min(img.w - 1), (y0 + 1).min(img.h - 1));
    let (fx, fy) = (x - x0 as f64, y - y0 as f64);
    let v = |xx: usize, yy: usize| img.data[yy * img.w + xx] as f64;
    Some(
        v(x0, y0) * (1.0 - fx) * (1.0 - fy)
            + v(x1, y0) * fx * (1.0 - fy)
            + v(x0, y1) * (1.0 - fx) * fy
            + v(x1, y1) * fx * fy,
    )
}

/// Width of one cross profile at each fraction in `fracs` plus 0.25, 0.75
/// (appended). `s` holds the profile with the fibre bright, sampled every
/// `step` px, centre at index `c`.
fn profile_widths(
    s: &[f64],
    c: usize,
    step: f64,
    half: usize,
    fracs: &[f64],
    contrast: f64,
    min_c: f64,
) -> Option<Vec<f64>> {
    let lo = c.saturating_sub(half);
    let hi = (c + half).min(s.len() - 1);
    let (ipk, &pk) = s[lo..=hi]
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(b.1))
        .map(|(k, v)| (k + lo, v))?;
    // Minimum on each side, until the profile rises again clearly.
    let side = |dir: i64| -> Option<(usize, f64)> {
        let mut j = ipk as i64;
        let (mut jm, mut m) = (ipk, pk);
        loop {
            j += dir;
            if j < 0 || j as usize >= s.len() {
                break;
            }
            let v = s[j as usize];
            // A flat background (or the far tail of the blur) is not a
            // lower minimum: stop moving it below 1 % of the contrast.
            if v < m - 0.01 * contrast {
                m = v;
                jm = j as usize;
            } else if v > m + 0.15 * (pk - m).max(0.0) + 0.05 * contrast {
                break;
            }
        }
        (jm != ipk).then_some((jm, m))
    };
    let (jl, ml) = side(-1)?;
    let (jr, mr) = side(1)?;
    let (cl, cr) = (pk - ml, pk - mr);
    if cl.min(cr) < min_c || cl.min(cr) < MIN_SIDE_RATIO * cl.max(cr) {
        return None;
    }
    // Do not let the side minimum sit at the end of the window (the fibre
    // is wider than the window or the background was not reached).
    if jl == 0 || jr == s.len() - 1 {
        return None;
    }
    let cross = |f: f64, dir: i64, m: f64, jm: usize| -> Option<f64> {
        let level = m + f * (pk - m);
        let mut j = ipk as i64;
        while j != jm as i64 {
            let k = j + dir;
            let (a, b) = (s[j as usize], s[k as usize]);
            if b < level {
                let t = (a - level) / (a - b);
                return Some((j as f64 + dir as f64 * t) * step);
            }
            j = k;
        }
        None
    };
    // Two fibres side by side: a dip between two maxima inside the 50 %
    // width. Such a profile is not one fibre.
    {
        let (l, r) = (cross(0.5, -1, ml, jl)?, cross(0.5, 1, mr, jr)?);
        let (a, b) = (((l / step).ceil()) as usize, ((r / step).floor()) as usize);
        if b > a + 2 {
            let seg = &s[a..=b];
            let c_min = cl.min(cr);
            let lmax = |range: std::ops::Range<usize>| {
                range.map(|k| seg[k]).fold(f64::NEG_INFINITY, f64::max)
            };
            for k in 1..seg.len() - 1 {
                let (left, right) = (lmax(0..k), lmax(k + 1..seg.len()));
                if left.min(right) - seg[k] > DIP_FRACTION * c_min {
                    return None;
                }
            }
        }
    }
    let mut out = Vec::with_capacity(fracs.len() + 2);
    for &f in fracs.iter().chain([0.25, 0.75].iter()) {
        let l = cross(f, -1, ml, jl)?;
        let r = cross(f, 1, mr, jr)?;
        out.push(r - l);
    }
    Some(out)
}

/// Measure the fibres of one image. `raw`: the grey image after the usual
/// preparation; `ignored`: zones to leave out; `sigma`: smoothing for the
/// segmentation; `fracs`: edge fractions (nominal first).
pub fn measure(
    raw: &GrayImage,
    ignored: Option<&[bool]>,
    sigma: f32,
    force: Option<bool>,
    fracs: &[f64],
) -> FibreImage {
    let (w, h) = (raw.w, raw.h);
    let g = gaussian_blur(raw, sigma.max(0.5));
    let t0 = otsu(&g.data);
    let (bg0, fg0, _) = levels(&g.data, t0, force);
    // Polarity: fibres are the ridges (a mat may cover most of the image,
    // so the minority grey class is not a guide). Unless given, the sign
    // with the larger total ridge response at a middle scale wins.
    let bright = force.unwrap_or_else(|| {
        // Per pixel, the best scale-normalised response of each sign over a
        // few scales (wide flat-topped fibres only respond at their own
        // scale). The foot of a bright fibre's edge curves like a dark ridge
        // but lies on a slope: the gradient (scale-normalised, as large
        // there as the curvature) is taken off; a true ridge centre has none.
        let (mut up, mut down) = (vec![0.0f64; w * h], vec![0.0f64; w * h]);
        for &s in [1.4f32, 2.8, 5.6, 11.0]
            .iter()
            .filter(|&&s| (s as usize) * 6 < w.min(h))
        {
            let gs = gaussian_blur(raw, s);
            let s2 = (s * s) as f64;
            for y in 1..h - 1 {
                for x in 1..w - 1 {
                    let v = |xx: usize, yy: usize| gs.data[yy * w + xx] as f64;
                    let c = v(x, y);
                    let ixx = v(x + 1, y) - 2.0 * c + v(x - 1, y);
                    let iyy = v(x, y + 1) - 2.0 * c + v(x, y - 1);
                    let ixy = 0.25
                        * (v(x + 1, y + 1) - v(x + 1, y - 1) - v(x - 1, y + 1) + v(x - 1, y - 1));
                    let m = 0.5 * (ixx + iyy);
                    let d = (0.25 * (ixx - iyy) * (ixx - iyy) + ixy * ixy).sqrt();
                    let gx = 0.5 * (v(x + 1, y) - v(x - 1, y));
                    let gy = 0.5 * (v(x, y + 1) - v(x, y - 1));
                    let slope = gx.hypot(gy) / s as f64;
                    // Bright ridge: most negative eigenvalue m - d; dark: m + d.
                    let i = y * w + x;
                    up[i] = up[i].max(s2 * (-(m - d) - (m + d).abs() - slope));
                    down[i] = down[i].max(s2 * ((m + d) - (m - d).abs() - slope));
                }
            }
        }
        up.iter().sum::<f64>() >= down.iter().sum::<f64>()
    });
    let (bg, fg) = if (fg0 > bg0) == bright {
        (bg0, fg0)
    } else {
        (fg0, bg0)
    };
    let contrast = (fg - bg).abs() as f64;
    let thr = 0.5 * (bg + fg);
    let fg_fraction = g
        .data
        .iter()
        .filter(|&&v| if bright { v > thr } else { v < thr })
        .count() as f64
        / (w * h).max(1) as f64;
    let sgn = if bright { 1.0f64 } else { -1.0 };
    // Ridge strength over scales: sigma^2 x (-lambda across), lowered when
    // the image also curves along the ridge (blobs, crossings).
    let mut strength = vec![0.0f64; w * h];
    let mut scale = vec![0.0f64; w * h];
    let mut nrm = vec![(0.0f64, 0.0f64); w * h];
    for &s in SCALES.iter().filter(|&&s| (s as usize) * 6 < w.min(h)) {
        let gs = gaussian_blur(raw, s);
        let v = |x: usize, y: usize| sgn * gs.data[y * w + x] as f64;
        let s2 = (s * s) as f64;
        for y in 1..h - 1 {
            for x in 1..w - 1 {
                let c = v(x, y);
                let ixx = v(x + 1, y) - 2.0 * c + v(x - 1, y);
                let iyy = v(x, y + 1) - 2.0 * c + v(x, y - 1);
                let ixy =
                    0.25 * (v(x + 1, y + 1) - v(x + 1, y - 1) - v(x - 1, y + 1) + v(x - 1, y - 1));
                let m = 0.5 * (ixx + iyy);
                let d = (0.25 * (ixx - iyy) * (ixx - iyy) + ixy * ixy).sqrt();
                let (la, lb) = (m - d, m + d); // la: most negative (across)
                if la >= 0.0 {
                    continue;
                }
                let r = s2 * (-la - lb.abs()).max(0.0);
                let i = y * w + x;
                if r > strength[i] {
                    strength[i] = r;
                    scale[i] = s as f64;
                    // Eigenvector of la: across the ridge.
                    let (ex, ey) = if ixy.abs() > 1e-12 {
                        (la - iyy, ixy)
                    } else if ixx < iyy {
                        (1.0, 0.0)
                    } else {
                        (0.0, 1.0)
                    };
                    let n = ex.hypot(ey).max(1e-12);
                    nrm[i] = (ex / n, ey / n);
                }
            }
        }
    }
    // Non-maximum suppression across the ridge, then hysteresis.
    let (hi_t, lo_t) = (RIDGE_HIGH * contrast, RIDGE_LOW * contrast);
    let at = |x: f64, y: f64| -> f64 {
        let (xi, yi) = (x.round(), y.round());
        if xi < 0.0 || yi < 0.0 || xi >= w as f64 || yi >= h as f64 {
            return 0.0;
        }
        strength[yi as usize * w + xi as usize]
    };
    let ridge: Vec<bool> = (0..w * h)
        .map(|i| {
            let r = strength[i];
            if r < lo_t {
                return false;
            }
            let (x, y) = ((i % w) as f64, (i / w) as f64);
            let (nx, ny) = nrm[i];
            r >= at(x + nx, y + ny) && r >= at(x - nx, y - ny)
        })
        .collect();
    let mut keep = vec![false; w * h];
    let mut stack: Vec<usize> = (0..w * h)
        .filter(|&i| ridge[i] && strength[i] >= hi_t)
        .collect();
    for &i in &stack {
        keep[i] = true;
    }
    while let Some(i) = stack.pop() {
        for j in neighbours(i, w, h) {
            if ridge[j] && !keep[j] {
                keep[j] = true;
                stack.push(j);
            }
        }
    }
    let mut cl = thin(&keep, w, h);
    if let Some(z) = ignored {
        for (c, &zz) in cl.iter_mut().zip(z) {
            if zz {
                *c = false;
            }
        }
    }
    let centreline_px = cl.iter().filter(|&&b| b).count();
    // Junctions: centreline pixels with three or more centreline neighbours.
    let deg = |i: usize, m: &[bool]| neighbours(i, w, h).filter(|&j| m[j]).count();
    let junction: Vec<bool> = (0..w * h).map(|i| cl[i] && deg(i, &cl) >= 3).collect();
    let seg: Vec<bool> = (0..w * h).map(|i| cl[i] && !junction[i]).collect();
    // Segments: 8-connected components of the centreline without junctions.
    let mut comp = vec![u32::MAX; w * h];
    let mut segments: Vec<Vec<usize>> = Vec::new();
    for s0 in 0..w * h {
        if !seg[s0] || comp[s0] != u32::MAX {
            continue;
        }
        let id = segments.len() as u32;
        let mut stack = vec![s0];
        comp[s0] = id;
        let mut px = Vec::new();
        while let Some(i) = stack.pop() {
            px.push(i);
            for j in neighbours(i, w, h) {
                if seg[j] && comp[j] == u32::MAX {
                    comp[j] = id;
                    stack.push(j);
                }
            }
        }
        segments.push(px);
    }
    let sm = gaussian_blur(raw, 0.7);
    // Noise of the profile image: robust SD of horizontal differences.
    let noise = {
        let mut d: Vec<f64> = (0..h)
            .flat_map(|y| (1..w).map(move |x| (y, x)))
            .map(|(y, x)| (sm.data[y * w + x] - sm.data[y * w + x - 1]).abs() as f64)
            .collect();
        if d.is_empty() {
            0.0
        } else {
            let k = d.len() / 2;
            1.4826 * *d.select_nth_unstable_by(k, f64::total_cmp).1 / std::f64::consts::SQRT_2
        }
    };
    let min_c = (MIN_SIDE_CONTRAST * contrast).max(4.0 * noise);
    let step = 0.25;
    let mut fibres = Vec::new();
    let (mut n_segments, mut n_rejected) = (0, 0);
    for px in &segments {
        let r_med = {
            let mut r: Vec<f64> = px.iter().map(|&i| scale[i]).collect();
            let m = r.len() / 2;
            *r.select_nth_unstable_by(m, f64::total_cmp).1
        };
        if px.len() < MIN_SEGMENT_PX || (px.len() as f64) < 2.0 * 2.0 * r_med {
            continue;
        }
        n_segments += 1;
        // Distance along the segment from its ends (pixels with at most one
        // neighbour in the segment, or touching a junction / ignored zone).
        let local: std::collections::HashMap<usize, usize> =
            px.iter().enumerate().map(|(k, &i)| (i, k)).collect();
        let mut d_end = vec![usize::MAX; px.len()];
        let mut queue = std::collections::VecDeque::new();
        for (k, &i) in px.iter().enumerate() {
            let inside = neighbours(i, w, h)
                .filter(|j| local.contains_key(j))
                .count();
            let near_cut =
                neighbours(i, w, h).any(|j| junction[j] || ignored.is_some_and(|z| z[j]));
            if inside <= 1 || near_cut {
                d_end[k] = 0;
                queue.push_back(k);
            }
        }
        while let Some(k) = queue.pop_front() {
            for j in neighbours(px[k], w, h) {
                if let Some(&kj) = local.get(&j) {
                    if d_end[kj] == usize::MAX {
                        d_end[kj] = d_end[k] + 1;
                        queue.push_back(kj);
                    }
                }
            }
        }
        let keep_from = (r_med + 1.0).ceil() as usize;
        let spacing = (0.5 * r_med).max(2.0) as usize;
        let mut chosen: Vec<usize> = Vec::new();
        let mut order: Vec<usize> = (0..px.len())
            .filter(|&k| d_end[k] != usize::MAX && d_end[k] >= keep_from)
            .collect();
        order.sort_by_key(|&k| d_end[k]);
        for k in order {
            let (x, y) = ((px[k] % w) as f64, (px[k] / w) as f64);
            if chosen.iter().all(|&c| {
                let (cx, cy) = ((px[c] % w) as f64, (px[c] / w) as f64);
                (cx - x).hypot(cy - y) >= spacing as f64
            }) {
                chosen.push(k);
            }
        }
        let mut per: Vec<Vec<f64>> = Vec::new();
        // Where the piece is reported: its sample farthest from the ends.
        let mid = chosen.last().copied();
        for &k in &chosen {
            let (x0, y0) = ((px[k] % w) as f64, (px[k] / w) as f64);
            // Local direction: principal axis of the centreline nearby.
            let rad = (1.5 * r_med).max(4.0);
            let near: Vec<(f64, f64)> = px
                .iter()
                .map(|&i| ((i % w) as f64 - x0, (i / w) as f64 - y0))
                .filter(|(dx, dy)| dx.hypot(*dy) <= rad)
                .collect();
            if near.len() < 3 {
                continue;
            }
            let (mut sxx, mut syy, mut sxy) = (0.0, 0.0, 0.0);
            let (mx, my) = (
                near.iter().map(|p| p.0).sum::<f64>() / near.len() as f64,
                near.iter().map(|p| p.1).sum::<f64>() / near.len() as f64,
            );
            for (dx, dy) in &near {
                sxx += (dx - mx) * (dx - mx);
                syy += (dy - my) * (dy - my);
                sxy += (dx - mx) * (dy - my);
            }
            let th = 0.5 * (2.0 * sxy).atan2(sxx - syy);
            let (nx, ny) = (-th.sin(), th.cos());
            let reach = 2.5 * r_med + 6.0;
            let nst = (reach / step).ceil() as i64;
            let mut s = Vec::with_capacity(2 * nst as usize + 1);
            let mut ok = true;
            for t in -nst..=nst {
                let tt = t as f64 * step;
                match bilinear(&sm, x0 + tt * nx, y0 + tt * ny) {
                    Some(v) => s.push(if bright { v } else { -v }),
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            let half = ((r_med.max(1.0) + 1.0) / step).ceil() as usize;
            if let Some(ws) = profile_widths(&s, nst as usize, step, half, fracs, contrast, min_c) {
                per.push(ws);
            }
        }
        if per.len() < MIN_PROFILES {
            n_rejected += 1;
            continue;
        }
        // Width changing along the piece (two fibres joining or parting):
        // interquartile range of the profile widths over their median.
        {
            let mut v: Vec<f64> = per.iter().map(|p| p[0]).collect();
            v.sort_by(f64::total_cmp);
            let q = |f: f64| v[((v.len() - 1) as f64 * f).round() as usize];
            if q(0.75) - q(0.25) > MAX_WIDTH_SPREAD * q(0.5) {
                n_rejected += 1;
                continue;
            }
        }
        let med = |k: usize| {
            let mut v: Vec<f64> = per.iter().map(|p| p[k]).collect();
            let m = v.len() / 2;
            *v.select_nth_unstable_by(m, f64::total_cmp).1
        };
        let nf = fracs.len();
        let at_mid = px[mid.unwrap_or(0)];
        fibres.push(Fibre {
            cx: (at_mid % w) as f64,
            cy: (at_mid / w) as f64,
            length_px: px.len(),
            n_profiles: per.len(),
            widths: (0..nf).map(med).collect(),
            w25: med(nf),
            w75: med(nf + 1),
        });
    }
    FibreImage {
        fibres,
        bright,
        otsu: t0,
        level_bg: bg,
        level_fg: fg,
        fg_fraction,
        centreline_px,
        n_segments,
        n_rejected,
        centreline: cl,
    }
}

/// Width of a bright box of width `wd` blurred with a Gaussian of `sigma`
/// where the profile is at fraction `f` of its peak.
pub fn blurred_width_at(wd: f64, sigma: f64, f: f64) -> f64 {
    if sigma <= 0.0 {
        return wd;
    }
    let prof = |x: f64| phi((x + wd / 2.0) / sigma) - phi((x - wd / 2.0) / sigma);
    let level = f * prof(0.0);
    let (mut lo, mut hi) = (0.0, wd / 2.0 + 8.0 * sigma);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if prof(mid) > level {
            lo = mid
        } else {
            hi = mid
        }
    }
    lo + hi
}

/// Blur sigma (px) of an image from its fibre pieces. For a blurred box the
/// ratio (w25 - w75) / w50 depends only on u = width / sigma (large for
/// thin fibres, -> 2 x 1.349 sigma / w for wide ones); each piece's ratio
/// gives its u and so its sigma = w50 / w50(u, 1). Median over pieces.
pub fn blur_sigma(fibres: &[&Fibre]) -> Option<f64> {
    // Table of (ratio, w50 at sigma 1) over u, log-spaced 0.2 .. 60.
    let table: Vec<(f64, f64)> = (0..240)
        .map(|k| {
            let u = 0.2 * (300.0f64).powf(k as f64 / 239.0);
            let (w25, w50, w75) = (
                blurred_width_at(u, 1.0, 0.25),
                blurred_width_at(u, 1.0, 0.5),
                blurred_width_at(u, 1.0, 0.75),
            );
            ((w25 - w75) / w50, w50)
        })
        .collect();
    let mut v: Vec<f64> = fibres
        .iter()
        .filter_map(|f| {
            let rho = (f.w25 - f.w75) / f.widths[0];
            if !(rho.is_finite() && rho > 0.0 && f.widths[0] > 0.0) {
                return None;
            }
            // Ratio decreases with u: find the bracket.
            if rho >= table[0].0 {
                return None; // thinner than the model resolves
            }
            let k = table.iter().position(|t| t.0 <= rho)?;
            let (a, b) = (table[k - 1], table[k]);
            let t = (a.0 - rho) / (a.0 - b.0);
            let w50n = a.1 + t * (b.1 - a.1);
            Some(f.widths[0] / w50n)
        })
        .filter(|s| s.is_finite() && *s > 0.0)
        .collect();
    if v.len() < 5 {
        return None;
    }
    let m = v.len() / 2;
    Some(*v.select_nth_unstable_by(m, f64::total_cmp).1)
}

fn phi(x: f64) -> f64 {
    0.5 * (1.0 + erf(x / std::f64::consts::SQRT_2))
}

fn erf(x: f64) -> f64 {
    // Abramowitz-Stegun 7.1.26 is too coarse here; use a series/continued
    // fraction split (relative error < 1e-12).
    let t = x.abs();
    let r = if t < 2.5 {
        let mut sum = t;
        let mut term = t;
        let t2 = t * t;
        let mut k = 0.0;
        loop {
            k += 1.0;
            term *= -t2 / k;
            let add = term / (2.0 * k + 1.0);
            sum += add;
            if add.abs() <= 1e-16 * sum.abs() || k > 200.0 {
                break;
            }
        }
        2.0 / std::f64::consts::PI.sqrt() * sum
    } else {
        // Continued fraction for erfc.
        let mut f = 0.0;
        for k in (1..60).rev() {
            f = (k as f64 / 2.0) / (t + f);
        }
        1.0 - (-t * t).exp() / std::f64::consts::PI.sqrt() / (t + f)
    };
    if x < 0.0 {
        -r
    } else {
        r
    }
}

/// 50 % width of a bright box of width `wd` blurred with a Gaussian of
/// `sigma` (half of the blurred peak).
pub fn blurred_width(wd: f64, sigma: f64) -> f64 {
    if sigma <= 0.0 {
        return wd;
    }
    let prof = |x: f64| phi((x + wd / 2.0) / sigma) - phi((x - wd / 2.0) / sigma);
    let half = 0.5 * prof(0.0);
    let (mut lo, mut hi) = (0.0, wd / 2.0 + 6.0 * sigma);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if prof(mid) > half {
            lo = mid
        } else {
            hi = mid
        }
    }
    lo + hi
}

/// True width whose blurred 50 % width is `measured` (None when the
/// measured width is at or below the blur's own width, 2.355 sigma).
pub fn deblur_width(measured: f64, sigma: f64) -> Option<f64> {
    if sigma <= 0.0 {
        return Some(measured);
    }
    if measured <= blurred_width(1e-6, sigma) {
        return None;
    }
    let (mut lo, mut hi) = (0.0, measured);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if blurred_width(mid, sigma) < measured {
            lo = mid
        } else {
            hi = mid
        }
    }
    Some(0.5 * (lo + hi))
}

/// True width whose blurred width at fraction `f` of the peak is
/// `measured` (None when not above the blur's own width at that level).
pub fn deblur_width_at(measured: f64, sigma: f64, f: f64) -> Option<f64> {
    if sigma <= 0.0 {
        return Some(measured);
    }
    if measured <= blurred_width_at(1e-6, sigma, f) {
        return None;
    }
    let (mut lo, mut hi) = (0.0, measured);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if blurred_width_at(mid, sigma, f) < measured {
            lo = mid
        } else {
            hi = mid
        }
    }
    Some(0.5 * (lo + hi))
}

/// Share of the foreground area covered by measurable fibre pieces (sum
/// of length x width of the pieces with clear cross profiles, over the
/// foreground pixels). A fibre mat comes out high; compact or agglomerated
/// particles low (their few short "pieces" cover little). `bright`: the
/// polarity of the foreground found by the particle analysis (the gaps
/// between bright particles must not be taken for dark fibres).
pub fn mat_coverage(img: &GrayImage, sigma: f32, edge_level: f64, bright: bool) -> f64 {
    let r = measure(img, None, sigma, Some(bright), &[edge_level]);
    let fg = r.fg_fraction * (img.w * img.h) as f64;
    if fg <= 0.0 {
        return 0.0;
    }
    r.fibres
        .iter()
        .map(|f| f.length_px as f64 * f.widths[0])
        .sum::<f64>()
        / fg
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn deblur_inverts_the_box_model() {
        for &(wd, s) in &[(2.0, 1.0), (4.0, 1.5), (10.0, 1.0)] {
            let m = blurred_width(wd, s);
            assert!((deblur_width(m, s).unwrap() - wd).abs() < 1e-6);
        }
        // Wide fibres: blur leaves the 50 % width unchanged.
        assert!((blurred_width(20.0, 1.0) - 20.0).abs() < 1e-6);
        assert!((erf(0.5) - 0.520_499_877_813_046_5).abs() < 1e-12);
        assert!((erf(3.0) - 0.999_977_909_503_001_4).abs() < 1e-12);
    }

    fn draw(w: usize, h: usize, lines: &[(f64, f64, f64, f64, f64)], blur: f32) -> GrayImage {
        // Supersampled anti-aliased lines (x0, y0, x1, y1, width).
        let mut data = vec![40.0f32; w * h];
        for y in 0..h {
            for x in 0..w {
                let mut cov = 0.0;
                for sy in 0..4 {
                    for sx in 0..4 {
                        let (px, py) = (
                            x as f64 + (sx as f64 + 0.5) / 4.0 - 0.5,
                            y as f64 + (sy as f64 + 0.5) / 4.0 - 0.5,
                        );
                        if lines.iter().any(|&(x0, y0, x1, y1, wd)| {
                            let (dx, dy) = (x1 - x0, y1 - y0);
                            let l2 = dx * dx + dy * dy;
                            let t = (((px - x0) * dx + (py - y0) * dy) / l2).clamp(0.0, 1.0);
                            let (qx, qy) = (x0 + t * dx, y0 + t * dy);
                            (px - qx).hypot(py - qy) <= wd / 2.0
                        }) {
                            cov += 1.0;
                        }
                    }
                }
                data[y * w + x] += 160.0 * cov / 16.0;
            }
        }
        let img = GrayImage { w, h, data };
        if blur > 0.0 {
            gaussian_blur(&img, blur)
        } else {
            img
        }
    }

    #[test]
    fn crossing_fibres_have_their_drawn_widths() {
        let img = draw(
            200,
            200,
            &[
                (10.0, 30.0, 190.0, 60.0, 6.0),
                (20.0, 180.0, 180.0, 120.0, 12.0),
                (100.0, 5.0, 110.0, 195.0, 9.0),
            ],
            1.0,
        );
        let r = measure(&img, None, 1.0, None, &[0.5, 0.35, 0.65]);
        assert!(r.bright && r.fibres.len() >= 4, "{}", r.fibres.len());
        let s = blur_sigma(&r.fibres.iter().collect::<Vec<_>>());
        for f in &r.fibres {
            let wd = f.widths[0];
            let near = [6.0, 12.0, 9.0]
                .iter()
                .map(|t| (wd - t).abs())
                .fold(f64::INFINITY, f64::min);
            assert!(
                near < 0.6,
                "width {wd:.2} at ({:.0},{:.0}), sigma {s:?}",
                f.cx,
                f.cy
            );
        }
    }

    #[test]
    fn particles_are_not_a_fibre_mat() {
        // Scattered discs against a mat of crossing bars, both bright.
        let (w, h) = (200, 200);
        let mut discs = GrayImage {
            w,
            h,
            data: vec![40.0; w * h],
        };
        let mut seed = 12345u64;
        let mut rnd = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 33) as f64 / (1u64 << 31) as f64
        };
        let mut placed: Vec<(f64, f64, f64)> = Vec::new();
        while placed.len() < 40 {
            let (cx, cy, r) = (
                10.0 + 180.0 * rnd(),
                10.0 + 180.0 * rnd(),
                5.0 + 4.0 * rnd(),
            );
            if placed
                .iter()
                .all(|&(x, y, q)| (x - cx).hypot(y - cy) > r + q + 3.0)
            {
                placed.push((cx, cy, r));
            }
        }
        for y in 0..h {
            for x in 0..w {
                if placed
                    .iter()
                    .any(|&(cx, cy, r)| (x as f64 - cx).hypot(y as f64 - cy) <= r)
                {
                    discs.data[y * w + x] = 200.0;
                }
            }
        }
        let discs = gaussian_blur(&discs, 1.0);
        let mat = draw(
            w,
            h,
            &[
                (5.0, 20.0, 195.0, 50.0, 6.0),
                (5.0, 110.0, 195.0, 90.0, 6.0),
                (5.0, 170.0, 195.0, 185.0, 6.0),
                (40.0, 5.0, 60.0, 195.0, 6.0),
                (150.0, 5.0, 130.0, 195.0, 6.0),
            ],
            1.0,
        );
        let (a, b) = (
            mat_coverage(&discs, 1.0, 0.5, true),
            mat_coverage(&mat, 1.0, 0.5, true),
        );
        assert!(a < 0.03 && b > 0.3, "discs {a:.3}, mat {b:.3}");
    }
}
