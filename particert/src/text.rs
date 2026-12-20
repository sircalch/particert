//! Text burned into images (instrument data bars, scale-bar labels, panel
//! letters, axis labels of figures): found as lines of glyphs and ignored.
//!
//! A glyph candidate is a thin stroke much darker (or brighter) than its
//! immediate neighbourhood (morphological black-hat / top-hat, window
//! HAT_WINDOW px). Candidates of similar height that overlap vertically and
//! follow each other closely form a line. A line is taken as text only if
//! (1) it has at least MIN_GLYPHS glyphs (TINY_GLYPHS for tiny text), most
//!     of them thin strokes;
//! (2) it is wider than tall;
//! (3) the background around the glyphs is flat (drawn text sits on a page,
//!     a data bar or a label box, not on a micrograph's texture);
//! (4) the glyphs contrast strongly with that background;
//! (5) re-segmented at mid-contrast, the shapes stay thin strokes (particles
//!     become filled blobs; the hat filter only rings them) and are not cut
//!     by the line's box;
//! (6) the ink is one flat tone (drawn), not shaded like a particle;
//! (7) some of the shapes are not convex (most letters and digits bend,
//!     branch or enclose a hole; rods and other convex particles do not).
//! The thresholds were set on figures and SEM data bars from Wikimedia
//! Commons and checked against four validation sets (BAM TiO2, expert SEM,
//! nNPipe HRTEM, BBBC039): no line found over the particles there.

use crate::annotations::{bbox, components};
use crate::image_io::GrayImage;

const HAT_WINDOW: usize = 15;
/// Glyph pixels: at least this fraction of the range below the closing
/// (dark text) or above the opening (bright text).
const HAT: f32 = 0.3;
/// Glyph height: at least MIN_H px and at most MAX_H of the image height;
/// width at most MAX_W_RATIO times the height.
const MIN_H: usize = 5;
const MAX_H: f64 = 0.08;
const MAX_W_RATIO: usize = 3;
/// Thin stroke: largest inscribed diameter / height at most this.
const STROKE: f32 = 0.4;
const STROKE_FRAC: f64 = 0.6;
/// Glyphs at most TINY_H px tall get STROKE_PX px of slack (a 2-px stroke
/// of 7-px text), and their lines need at least TINY_GLYPHS glyphs.
const TINY_H: usize = 10;
const STROKE_PX: f32 = 1.5;
const TINY_LINE: usize = 12;
const TINY_GLYPHS: usize = 4;
/// Linking: horizontal gap at most GAP x the taller height, vertical
/// overlap at least half the smaller height, heights within HEIGHT_RATIO.
const GAP: f64 = 1.2;
const HEIGHT_RATIO: f64 = 2.5;
const MIN_GLYPHS: usize = 3;
/// Flat background: at least FLAT_FRAC of it within FLAT_TOL of its median.
const FLAT_TOL: f32 = 0.1;
const FLAT_FRAC: f64 = 0.75;
/// Glyph contrast against the background, fraction of the range.
const CONTRAST: f32 = 0.45;
/// Flat ink: at least INK_FRAC of the ink within INK_TOL of the ink tone.
const INK_TOL: f32 = 0.2;
const INK_FRAC: f64 = 0.5;
/// Non-convex shape: pixels / lattice points of its convex hull below
/// CONVEX; a line needs at least NONCONVEX_FRAC of its thin shapes so.
const CONVEX: f64 = 0.8;
const NONCONVEX_FRAC: f64 = 0.3;

/// Lines of text in the image: the zone to ignore (each line's box widened
/// by 30 % of its height + 2 px) and the number of lines. The zone's pixels
/// are set to the line's background level, so that text does not enter
/// thresholds or segmentation.
pub fn find_text(img: &mut GrayImage) -> Option<(Vec<bool>, usize)> {
    let (w, h) = (img.w, img.h);
    let n = w * h;
    if w < 32 || h < 32 {
        return None;
    }
    let (lo, hi) = img
        .data
        .iter()
        .fold((f32::INFINITY, f32::NEG_INFINITY), |(a, b), &v| {
            (a.min(v), b.max(v))
        });
    let r = hi - lo;
    if !(r > 0.0) {
        return None;
    }
    let a = img.data.clone();
    let mut zone = vec![false; n];
    let mut fills: Vec<(usize, usize, usize, usize, f32)> = Vec::new();
    for dark in [true, false] {
        // Black-hat (closing - image) for dark text, top-hat for bright.
        let m: Vec<bool> = if dark {
            let c = filter(&filter(&a, w, h, HAT_WINDOW, true), w, h, HAT_WINDOW, false);
            c.iter().zip(&a).map(|(c, v)| c - v >= HAT * r).collect()
        } else {
            let o = filter(&filter(&a, w, h, HAT_WINDOW, false), w, h, HAT_WINDOW, true);
            a.iter().zip(&o).map(|(v, o)| v - o >= HAT * r).collect()
        };
        if m.iter().filter(|&&b| b).count() as f64 > 0.6 * n as f64 {
            continue;
        }
        let comps = components(&m, w, h);
        let mut lab = vec![usize::MAX; n];
        // Glyphs: (y0, y1, x0, x1) end-exclusive, thin, component index.
        let mut g: Vec<(usize, usize, usize, usize, bool, usize)> = Vec::new();
        for (ci, c) in comps.iter().enumerate() {
            let (x0, y0, x1, y1) = bbox(c, w);
            let (gw, gh) = (x1 - x0 + 1, y1 - y0 + 1);
            if gh < MIN_H || gh as f64 > MAX_H * h as f64 || gw > MAX_W_RATIO * gh {
                continue;
            }
            for &i in c {
                lab[i] = ci;
            }
            let mut cm = vec![false; gw * gh];
            for &i in c {
                cm[(i / w - y0) * gw + (i % w - x0)] = true;
            }
            let thin = is_thin(&cm, gw, gh);
            g.push((y0, y1 + 1, x0, x1 + 1, thin, ci));
        }
        // Union-find over glyphs in reading order.
        let k = g.len();
        let mut par: Vec<usize> = (0..k).collect();
        fn find(par: &mut [usize], mut x: usize) -> usize {
            while par[x] != x {
                par[x] = par[par[x]];
                x = par[x];
            }
            x
        }
        let mut order: Vec<usize> = (0..k).collect();
        order.sort_by_key(|&i| g[i].2);
        for (ii, &i) in order.iter().enumerate() {
            let (y0, y1, _, x1, _, _) = g[i];
            let hi_ = y1 - y0;
            for &j in &order[ii + 1..] {
                let (yy0, yy1, xx0, _, _, _) = g[j];
                let hj = yy1 - yy0;
                if xx0 as f64 - x1 as f64 > GAP * hi_.max(hj) as f64 {
                    break;
                }
                let ov = y1.min(yy1) as i64 - y0.max(yy0) as i64;
                if ov as f64 >= 0.5 * hi_.min(hj) as f64
                    && hi_.max(hj) as f64 <= HEIGHT_RATIO * hi_.min(hj) as f64
                {
                    let (a_, b_) = (find(&mut par, i), find(&mut par, j));
                    par[a_] = b_;
                }
            }
        }
        let mut groups: std::collections::BTreeMap<usize, Vec<usize>> = Default::default();
        for i in 0..k {
            let root = find(&mut par, i);
            groups.entry(root).or_default().push(i);
        }
        for mem in groups.values() {
            let n_thin = mem.iter().filter(|&&i| g[i].4).count();
            if mem.len() < MIN_GLYPHS || (n_thin as f64) < (STROKE_FRAC * mem.len() as f64).max(2.0)
            {
                continue;
            }
            let y0 = mem.iter().map(|&i| g[i].0).min().unwrap();
            let y1 = mem.iter().map(|&i| g[i].1).max().unwrap();
            let x0 = mem.iter().map(|&i| g[i].2).min().unwrap();
            let x1 = mem.iter().map(|&i| g[i].3).max().unwrap();
            if ((x1 - x0) as f64) < 1.5 * (y1 - y0) as f64 {
                continue;
            }
            if y1 - y0 <= TINY_LINE && mem.len() < TINY_GLYPHS {
                continue;
            }
            let ids: Vec<usize> = mem.iter().map(|&i| g[i].5).collect();
            let is_glyph = |i: usize| lab[i] != usize::MAX && ids.contains(&lab[i]);
            // Background: box pixels more than 2 px (city block) from any glyph.
            let mut near = vec![false; (y1 - y0) * (x1 - x0)];
            let bw = x1 - x0;
            for y in y0..y1 {
                for x in x0..x1 {
                    if is_glyph(y * w + x) {
                        for yy in y.saturating_sub(2).max(y0)..(y + 3).min(y1) {
                            for xx in x.saturating_sub(2).max(x0)..(x + 3).min(x1) {
                                if yy.abs_diff(y) + xx.abs_diff(x) <= 2 {
                                    near[(yy - y0) * bw + (xx - x0)] = true;
                                }
                            }
                        }
                    }
                }
            }
            let mut bg = Vec::new();
            let mut gl = Vec::new();
            for y in y0..y1 {
                for x in x0..x1 {
                    let i = y * w + x;
                    if is_glyph(i) {
                        gl.push(a[i]);
                    } else if !near[(y - y0) * bw + (x - x0)] {
                        bg.push(a[i]);
                    }
                }
            }
            if bg.len() < 10 || gl.is_empty() {
                continue;
            }
            let bmed = quantile(&mut bg.clone(), 0.5);
            let flat = bg
                .iter()
                .filter(|&&v| (v - bmed).abs() <= FLAT_TOL * r)
                .count();
            if (flat as f64) < FLAT_FRAC * bg.len() as f64 {
                continue;
            }
            let q = quantile(&mut gl, if dark { 0.1 } else { 0.9 });
            if (q - bmed).abs() < CONTRAST * r {
                continue;
            }
            // Re-segment at mid-contrast in the box widened by half a line.
            let thr = 0.5 * (q + bmed);
            let pp = ((y1 - y0) / 2).max(3);
            let (bx0, by0) = (x0.saturating_sub(pp), y0.saturating_sub(pp));
            let (bx1, by1) = ((x1 + pp).min(w), (y1 + pp).min(h));
            let (ww, hh) = (bx1 - bx0, by1 - by0);
            let ink: Vec<bool> = (0..ww * hh)
                .map(|k| {
                    let v = a[(by0 + k / ww) * w + bx0 + k % ww];
                    if dark {
                        v < thr
                    } else {
                        v > thr
                    }
                })
                .collect();
            // Shapes that overlap the line itself (not a neighbouring line).
            let (mut thin, mut tot, mut cut, mut bent) = (0usize, 0usize, 0usize, 0usize);
            let (mut area_all, mut area_thin) = (0usize, 0usize);
            for c in components(&ink, ww, hh) {
                let (cx0, cy0, cx1, cy1) = bbox(&c, ww);
                if by0 + cy1 < y0 || by0 + cy0 >= y1 || bx0 + cx1 < x0 || bx0 + cx0 >= x1 {
                    continue;
                }
                area_all += c.len();
                if cx0 == 0 || cy0 == 0 || cx1 == ww - 1 || cy1 == hh - 1 {
                    cut += 1;
                    continue;
                }
                let (cw, ch) = (cx1 - cx0 + 1, cy1 - cy0 + 1);
                if ch < MIN_H {
                    continue;
                }
                let mut cm = vec![false; cw * ch];
                for &i in &c {
                    cm[(i / ww - cy0) * cw + (i % ww - cx0)] = true;
                }
                tot += 1;
                if is_thin(&cm, cw, ch) {
                    thin += 1;
                    area_thin += c.len();
                    if solidity(&cm, cw, ch) < CONVEX {
                        bent += 1;
                    }
                }
            }
            // Most shapes thin, few cut by the box, and the thin shapes hold
            // most of the ink (particles are filled blobs).
            if tot == 0
                || (thin as f64) < STROKE_FRAC * tot as f64
                || cut > tot
                || 2 * area_thin < area_all
                || (bent as f64) < NONCONVEX_FRAC * thin as f64
            {
                continue;
            }
            let iv: Vec<f32> = (0..ww * hh)
                .filter(|&k| ink[k])
                .map(|k| a[(by0 + k / ww) * w + bx0 + k % ww])
                .collect();
            let flat_ink = iv.iter().filter(|&&v| (v - q).abs() <= INK_TOL * r).count();
            if (flat_ink as f64) < INK_FRAC * iv.len().max(1) as f64 {
                continue;
            }
            let p = (3 * (y1 - y0)) / 10 + 2;
            let (zx0, zy0) = (x0.saturating_sub(p), y0.saturating_sub(p));
            let (zx1, zy1) = ((x1 + p).min(w), (y1 + p).min(h));
            for y in zy0..zy1 {
                for x in zx0..zx1 {
                    zone[y * w + x] = true;
                }
            }
            fills.push((zx0, zy0, zx1, zy1, bmed));
        }
    }
    if fills.is_empty() {
        return None;
    }
    for &(x0, y0, x1, y1, v) in &fills {
        for y in y0..y1 {
            for x in x0..x1 {
                img.data[y * w + x] = v;
            }
        }
    }
    Some((zone, fills.len()))
}

/// Thin stroke: largest inscribed diameter at most STROKE x the height
/// (plus STROKE_PX px for tiny glyphs).
fn is_thin(m: &[bool], w: usize, h: usize) -> bool {
    let slack = if h <= TINY_H { STROKE_PX } else { 0.0 };
    2.0 * max_inscribed(m, w, h) <= STROKE * h as f32 + slack
}

/// Pixels / lattice points of the convex hull of the pixel centres (1 for
/// a digitally convex shape).
fn solidity(m: &[bool], w: usize, h: usize) -> f64 {
    let pts: Vec<_> = (0..w * h)
        .filter(|&k| m[k])
        .map(|k| ((k % w) as i64, (k / w) as i64))
        .collect();
    let n = pts.len() as f64;
    let hull = crate::measure::convex_hull(pts);
    if hull.len() < 3 {
        return 1.0;
    }
    (n / crate::measure::hull_lattice_points(&hull)).min(1.0)
}

/// Separable square max (or min) filter of side k.
fn filter(a: &[f32], w: usize, h: usize, k: usize, max: bool) -> Vec<f32> {
    let r = k / 2;
    let pick = |x: f32, y: f32| if max { x.max(y) } else { x.min(y) };
    let init = if max {
        f32::NEG_INFINITY
    } else {
        f32::INFINITY
    };
    let mut t = vec![0f32; a.len()];
    for y in 0..h {
        for x in 0..w {
            let mut v = init;
            for xx in x.saturating_sub(r)..=(x + r).min(w - 1) {
                v = pick(v, a[y * w + xx]);
            }
            t[y * w + x] = v;
        }
    }
    let mut o = vec![0f32; a.len()];
    for y in 0..h {
        for x in 0..w {
            let mut v = init;
            for yy in y.saturating_sub(r)..=(y + r).min(h - 1) {
                v = pick(v, t[yy * w + x]);
            }
            o[y * w + x] = v;
        }
    }
    o
}

/// Largest distance from a mask pixel to the nearest pixel outside the mask
/// (the frame counts as outside): chamfer 1 / sqrt 2, close to Euclidean.
fn max_inscribed(m: &[bool], w: usize, h: usize) -> f32 {
    let (pw, ph) = (w + 2, h + 2);
    let mut d = vec![0f32; pw * ph];
    for y in 0..h {
        for x in 0..w {
            if m[y * w + x] {
                d[(y + 1) * pw + x + 1] = f32::INFINITY;
            }
        }
    }
    let s2 = std::f32::consts::SQRT_2;
    for y in 1..ph - 1 {
        for x in 1..pw - 1 {
            let i = y * pw + x;
            if d[i] > 0.0 {
                let v = d[i]
                    .min(d[i - 1] + 1.0)
                    .min(d[i - pw] + 1.0)
                    .min(d[i - pw - 1] + s2)
                    .min(d[i - pw + 1] + s2);
                d[i] = v;
            }
        }
    }
    let mut best = 0f32;
    for y in (1..ph - 1).rev() {
        for x in (1..pw - 1).rev() {
            let i = y * pw + x;
            if d[i] > 0.0 {
                let v = d[i]
                    .min(d[i + 1] + 1.0)
                    .min(d[i + pw] + 1.0)
                    .min(d[i + pw + 1] + s2)
                    .min(d[i + pw - 1] + s2);
                d[i] = v;
                best = best.max(v);
            }
        }
    }
    best
}

fn quantile(v: &mut [f32], q: f64) -> f32 {
    let k = ((v.len() - 1) as f64 * q).round() as usize;
    *v.select_nth_unstable_by(k, |a, b| a.partial_cmp(b).unwrap())
        .1
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Draw a 5x7 glyph of thin strokes ("H"-like) at (x, y), scale s.
    fn glyph(d: &mut [f32], w: usize, x: usize, y: usize, s: usize, v: f32) {
        for yy in 0..7 * s {
            for xx in 0..5 * s {
                let (cx, cy) = (xx / s, yy / s);
                if cx == 0 || cx == 4 || cy == 3 {
                    d[(y + yy) * w + x + xx] = v;
                }
            }
        }
    }

    /// Dark text on a white margin is found and blanked; a row of filled
    /// dark disks on the same white is not text.
    #[test]
    fn text_line_found_disks_not() {
        let (w, h) = (300, 200);
        let mut d = vec![250f32; w * h];
        for k in 0..5 {
            glyph(&mut d, w, 20 + k * 14, 20, 2, 10.0);
        }
        for k in 0..5 {
            let (cx, cy) = (40.0 + k as f32 * 22.0, 120.0);
            for y in 0..h {
                for x in 0..w {
                    if ((x as f32 - cx).powi(2) + (y as f32 - cy).powi(2)).sqrt() < 8.0 {
                        d[y * w + x] = 10.0;
                    }
                }
            }
        }
        let mut img = GrayImage { w, h, data: d };
        let (zone, n) = find_text(&mut img).expect("text found");
        assert_eq!(n, 1);
        assert!(zone[27 * w + 40] && !zone[120 * w + 40]);
        assert!(img.data[27 * w + 21] > 200.0, "glyph blanked");
        assert!(img.data[120 * w + 40] < 50.0, "disk kept");
    }

    /// A row of thin, uniform rods (convex, like nanorods) on a flat
    /// background is not text.
    #[test]
    fn row_of_rods_is_not_text() {
        let (w, h) = (300, 120);
        let mut d = vec![50f32; w * h];
        for k in 0..6 {
            let x0 = 30 + k * 30;
            for y in 30..70 {
                for x in x0..x0 + 6 {
                    d[y * w + x] = 200.0;
                }
            }
        }
        let mut img = GrayImage { w, h, data: d };
        assert!(find_text(&mut img).is_none());
    }
}
