//! Burned-in annotations: scale bars, text and label boxes drawn into the
//! image (typical of JPEG/PNG exports and screenshots) at the extreme grey
//! value. Left in place they are taken for particles, and a single white
//! scale bar can shift the intensity levels of the whole image.
//!
//! An extreme-valued region is treated as an annotation only when
//! (1) the extreme value is separated from the image's own intensities: few
//!     pixels lie just below it, so it is not the top of a continuous tail
//!     (saturated particles and bright edges reach it gradually), and
//! (2) its shape is a drawn one: a filled rectangle (bar, label box) or thin
//!     strokes (text, outlines), not a compact blob,
//! (3) it steps straight to the background: a few pixels away the image is
//!     far from the extreme value (a saturated object is surrounded by its
//!     own bright shoulder), and
//! (4) a scale bar is among the regions: a long, filled rectangle. Without
//!     one nothing is masked (thin clipped gaps between dense particles look
//!     like strokes).
//!
//! The regions found, widened by two pixels (antialiasing, JPEG ringing),
//! are filled with the median of the pixels around them.

use crate::image_io::GrayImage;

/// Fraction of the intensity range counted as "at the extreme value".
const TOL: f32 = 0.02;
/// Band below the extreme value (fraction of the range) that must be nearly
/// empty for the extreme value to stand apart.
const BAND: f32 = 0.10;
/// Pixels in the band, relative to the extreme-valued pixels, below which
/// the extreme value stands apart.
const MAX_BAND_RATIO: f64 = 0.5;
/// Annotations cover at most this fraction of the image.
const MAX_FRACTION: f64 = 0.05;
/// A filled rectangle: area / bounding-box area at least this.
const RECT_FILL: f64 = 0.9;
/// Thin strokes: removed by at most this many 3x3 erosions.
const MAX_STROKE_EROSIONS: usize = 3;
/// Widening of the mask in pixels.
const GROW: usize = 2;
/// The pixels a few steps outside a region lie at least this fraction of the
/// range away from the extreme value.
const STEP: f32 = 0.4;
/// Distance of the surrounding pixels examined, in pixels.
const RING: i64 = 3;
/// A scale bar: filled rectangle at least this long (and 3 % of the width)
/// and this many times longer than thick.
const BAR_MIN_LEN: usize = 20;
const BAR_ASPECT: usize = 4;

/// Mask annotations in place. Returns a note describing what was masked, or
/// None if nothing was found.
pub fn mask_annotations(img: &mut GrayImage) -> Option<String> {
    let (w, h) = (img.w, img.h);
    let n = w * h;
    if n == 0 {
        return None;
    }
    let (mn, mx) = img
        .data
        .iter()
        .fold((f32::INFINITY, f32::NEG_INFINITY), |(a, b), &v| {
            (a.min(v), b.max(v))
        });
    let range = mx - mn;
    if !(range > 0.0) {
        return None;
    }
    let mut mask = vec![false; n];
    let mut found = Vec::new();
    for bright in [true, false] {
        let ext = if bright { mx } else { mn };
        let dist = |v: f32| if bright { ext - v } else { v - ext };
        let at: Vec<bool> = img.data.iter().map(|&v| dist(v) <= TOL * range).collect();
        let c_at = at.iter().filter(|&&b| b).count();
        if c_at == 0 || c_at as f64 > MAX_FRACTION * n as f64 {
            continue;
        }
        let c_band = img
            .data
            .iter()
            .filter(|&&v| {
                let d = dist(v);
                d > TOL * range && d <= BAND * range
            })
            .count();
        if c_band as f64 > MAX_BAND_RATIO * c_at as f64 {
            continue;
        }
        let cands: Vec<Vec<usize>> = components(&at, w, h)
            .into_iter()
            .filter(|c| c.len() >= 6 && drawn_shape(c, w))
            .filter(|c| {
                ring_median(&img.data, &at, c, w, h).is_some_and(|m| dist(m) > STEP * range)
            })
            .collect();
        if !cands.iter().any(|c| is_bar(c, w)) {
            continue;
        }
        let n_regions = cands.len();
        for c in &cands {
            for &i in c {
                mask[i] = true;
            }
        }
        if n_regions > 0 {
            found.push(format!(
                "{n_regions} {} region(s)",
                if bright { "white" } else { "black" }
            ));
        }
    }
    if found.is_empty() {
        return None;
    }
    let mask = grow(&mask, w, h, GROW);
    let ring = grow(&mask, w, h, GROW + 4);
    let n_masked = mask.iter().filter(|&&b| b).count();
    // Fill each masked component with the median of its surrounding ring.
    for comp in components(&mask, w, h) {
        let (x0, y0, x1, y1) = bbox(&comp, w);
        let pad = GROW + 4;
        let (x0, y0) = (x0.saturating_sub(pad), y0.saturating_sub(pad));
        let (x1, y1) = ((x1 + pad).min(w - 1), (y1 + pad).min(h - 1));
        let mut around: Vec<f32> = (y0..=y1)
            .flat_map(|y| (x0..=x1).map(move |x| y * w + x))
            .filter(|&i| ring[i] && !mask[i])
            .map(|i| img.data[i])
            .collect();
        if around.is_empty() {
            continue;
        }
        let m = around.len() / 2;
        let fill = *around
            .select_nth_unstable_by(m, |a, b| a.partial_cmp(b).unwrap())
            .1;
        for &i in &comp {
            img.data[i] = fill;
        }
    }
    Some(format!(
        "burned-in annotations masked (scale bar, text or label box drawn at the extreme grey value): {}, {n_masked} pixels",
        found.join(", ")
    ))
}

/// 8-connected components of `m`, as lists of pixel indices.
fn components(m: &[bool], w: usize, h: usize) -> Vec<Vec<usize>> {
    let mut seen = vec![false; m.len()];
    let mut out = Vec::new();
    let mut stack = Vec::new();
    for s in 0..m.len() {
        if !m[s] || seen[s] {
            continue;
        }
        seen[s] = true;
        stack.push(s);
        let mut comp = Vec::new();
        while let Some(i) = stack.pop() {
            comp.push(i);
            let (x, y) = (i % w, i / w);
            for dy in -1i64..=1 {
                for dx in -1i64..=1 {
                    let (xx, yy) = (x as i64 + dx, y as i64 + dy);
                    if xx < 0 || yy < 0 || xx >= w as i64 || yy >= h as i64 {
                        continue;
                    }
                    let j = yy as usize * w + xx as usize;
                    if m[j] && !seen[j] {
                        seen[j] = true;
                        stack.push(j);
                    }
                }
            }
        }
        out.push(comp);
    }
    out
}

/// Median of the pixels RING steps (in the 8 directions) outside a region,
/// skipping pixels that are themselves at the extreme value.
fn ring_median(data: &[f32], at: &[bool], comp: &[usize], w: usize, h: usize) -> Option<f32> {
    let mut v = Vec::new();
    for &i in comp {
        let (x, y) = ((i % w) as i64, (i / w) as i64);
        for (dx, dy) in [
            (-1, -1),
            (0, -1),
            (1, -1),
            (-1, 0),
            (1, 0),
            (-1, 1),
            (0, 1),
            (1, 1),
        ] {
            let (xx, yy) = (x + dx * RING, y + dy * RING);
            if xx < 0 || yy < 0 || xx >= w as i64 || yy >= h as i64 {
                continue;
            }
            let j = yy as usize * w + xx as usize;
            if !at[j] {
                v.push(data[j]);
            }
        }
    }
    if v.is_empty() {
        return None;
    }
    let m = v.len() / 2;
    Some(
        *v.select_nth_unstable_by(m, |a, b| a.partial_cmp(b).unwrap())
            .1,
    )
}

/// A scale bar: a long, thin, filled rectangle.
fn is_bar(comp: &[usize], w: usize) -> bool {
    let (x0, y0, x1, y1) = bbox(comp, w);
    let (bw, bh) = (x1 - x0 + 1, y1 - y0 + 1);
    let (long, short) = (bw.max(bh), bw.min(bh));
    comp.len() as f64 >= RECT_FILL * (bw * bh) as f64
        && long >= BAR_MIN_LEN.max(w * 3 / 100)
        && long >= BAR_ASPECT * short
}

fn bbox(comp: &[usize], w: usize) -> (usize, usize, usize, usize) {
    comp.iter()
        .fold((usize::MAX, usize::MAX, 0, 0), |(x0, y0, x1, y1), &i| {
            let (x, y) = (i % w, i / w);
            (x0.min(x), y0.min(y), x1.max(x), y1.max(y))
        })
}

/// A filled rectangle (at least 2 px thick) or thin strokes.
fn drawn_shape(comp: &[usize], w: usize) -> bool {
    let (x0, y0, x1, y1) = bbox(comp, w);
    let (bw, bh) = (x1 - x0 + 1, y1 - y0 + 1);
    let fill = comp.len() as f64 / (bw * bh) as f64;
    if fill >= RECT_FILL && bw.min(bh) >= 2 && bw.max(bh) >= 4 {
        return true;
    }
    // Thin strokes: the component vanishes after a few 3x3 erosions, and it
    // is elongated enough not to be a small dot.
    if bw.max(bh) < 8 {
        return false;
    }
    let mut cur: Vec<bool> = vec![false; bw * bh];
    for &i in comp {
        cur[(i / w - y0) * bw + (i % w - x0)] = true;
    }
    for _ in 0..MAX_STROKE_EROSIONS {
        let prev = cur.clone();
        let on = |x: i64, y: i64| {
            x >= 0 && y >= 0 && x < bw as i64 && y < bh as i64 && prev[y as usize * bw + x as usize]
        };
        for y in 0..bh {
            for x in 0..bw {
                if prev[y * bw + x] {
                    let all = (-1i64..=1)
                        .all(|dy| (-1i64..=1).all(|dx| on(x as i64 + dx, y as i64 + dy)));
                    cur[y * bw + x] = all;
                }
            }
        }
        if !cur.iter().any(|&b| b) {
            return true;
        }
    }
    false
}

/// Dilate `m` by `r` pixels (square structuring element).
fn grow(m: &[bool], w: usize, h: usize, r: usize) -> Vec<bool> {
    let mut row = vec![false; m.len()];
    for y in 0..h {
        for x in 0..w {
            if m[y * w + x] {
                for xx in x.saturating_sub(r)..=(x + r).min(w - 1) {
                    row[y * w + xx] = true;
                }
            }
        }
    }
    let mut out = vec![false; m.len()];
    for y in 0..h {
        for x in 0..w {
            if row[y * w + x] {
                for yy in y.saturating_sub(r)..=(y + r).min(h - 1) {
                    out[yy * w + x] = true;
                }
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn scene() -> GrayImage {
        // Background ~60, particles up to ~200 with soft edges.
        let (w, h) = (200, 150);
        let mut data = vec![0f32; w * h];
        for y in 0..h {
            for x in 0..w {
                let mut v = 60.0 + ((x * 7 + y * 13) % 11) as f32;
                for (cx, cy) in [(40.0, 40.0), (100.0, 70.0), (150.0, 40.0)] {
                    let d = ((x as f32 - cx).powi(2) + (y as f32 - cy).powi(2)).sqrt();
                    v += 140.0 / (1.0 + ((d - 12.0) / 1.5).exp());
                }
                data[y * w + x] = v;
            }
        }
        GrayImage { w, h, data }
    }

    #[test]
    fn masks_a_white_scale_bar_and_text() {
        let mut g = scene();
        let w = g.w;
        for y in 130..136 {
            for x in 120..180 {
                g.data[y * w + x] = 255.0;
            }
        }
        // A thin "1" and an "L" as text strokes.
        for y in 115..127 {
            g.data[y * w + 130] = 255.0;
            g.data[y * w + 140] = 255.0;
        }
        for x in 140..147 {
            g.data[126 * w + x] = 255.0;
        }
        let note = mask_annotations(&mut g).expect("annotations found");
        assert!(note.contains("white"), "{note}");
        assert!(g.data.iter().all(|&v| v < 240.0));
        // The particles are untouched.
        assert!(g.data[40 * w + 40] > 190.0);
    }

    #[test]
    fn needs_a_scale_bar() {
        // Thin black strokes alone (e.g. clipped gaps between particles)
        // are left as they are.
        let mut g = scene();
        let w = g.w;
        for y in 20..60 {
            g.data[y * w + 70] = 0.0;
        }
        assert!(mask_annotations(&mut g).is_none());
    }

    #[test]
    fn leaves_saturated_particles_alone() {
        // Particles that reach the extreme value gradually are not masked.
        let mut g = scene();
        for v in g.data.iter_mut() {
            *v = v.min(185.0);
        }
        let before = g.data.clone();
        assert!(mask_annotations(&mut g).is_none());
        assert_eq!(g.data, before);
    }
}
