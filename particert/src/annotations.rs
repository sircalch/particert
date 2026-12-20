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
//! (4) a scale bar is among the regions: a long, filled rectangle, or a
//!     label box: a rectangle at the extreme value holding text (dark
//!     strokes fully inside it), such as the panel letters of journal
//!     figures. Without one nothing is masked (thin clipped gaps between
//!     dense particles look like strokes). A label box is masked whole,
//!     its text included.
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
/// Label box: once the text inside is filled, at least this fraction of its
/// bounding box; each side at least BOX_MIN_SIDE px; the text (holes) at
/// least BOX_MIN_TEXT of the box; the box at most BOX_MAX_FRACTION of the
/// image.
const BOX_FILL: f64 = 0.97;
const BOX_MIN_SIDE: usize = 10;
const BOX_MIN_TEXT: f64 = 0.02;
const BOX_MAX_FRACTION: f64 = 0.03;
/// Composite-figure gutters: flat within this fraction of the range, mean
/// within GUTTER_EXT of the white or black extreme, at least GUTTER_SIDE of
/// the image on each side; the extreme grey covers at most
/// GUTTER_MAX_EXTREME of the image (true figures: 4-36 %; fluorescence and
/// dark SEM frames with empty rows: 72-97 %).
const GUTTER_FLAT: f32 = 0.015;
const GUTTER_EXT: f32 = 0.03;
const GUTTER_SIDE: f64 = 0.15;
const GUTTER_MAX_EXTREME: f64 = 0.5;
/// Framed inset: its rectangle covers this fraction of the image.
const INSET_MIN: f64 = 0.04;
const INSET_MAX: f64 = 0.5;

/// Colour marks (frames, arrows, boxes drawn in colour on a grey
/// micrograph): grown by GROW px, each filled with the median of the grey
/// ring around it. Returns the masked zone (objects touching it are left
/// out) and a note.
pub fn mask_colour(img: &mut GrayImage, marks: &[bool]) -> Option<(Vec<bool>, String)> {
    let (w, h) = (img.w, img.h);
    if marks.len() != w * h || !marks.iter().any(|&b| b) {
        return None;
    }
    let mask = grow(marks, w, h, GROW);
    let ring = grow(&mask, w, h, GROW + 4);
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
    let n = mask.iter().filter(|&&b| b).count();
    Some((
        mask,
        format!("colour marks ignored (frame, arrows or boxes drawn in colour): {n} pixels; objects touching them are left out"),
    ))
}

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
        // Many pixels just below the extreme value (saturated particles):
        // only the unmistakable shapes, label boxes and scale bars, are
        // masked; text strokes are left alone.
        let crowded = c_band as f64 > MAX_BAND_RATIO * c_at as f64;
        let steps = |c: &[usize]| {
            ring_median(&img.data, &at, c, w, h).is_some_and(|m| dist(m) > STEP * range)
        };
        let comps = components(&at, w, h);
        // Label boxes (text inside), masked whole.
        let boxes: Vec<Vec<usize>> = comps
            .iter()
            .filter_map(|c| label_box(c, w, n))
            .filter(|b| steps(b))
            .collect();
        let mut cands: Vec<Vec<usize>> = comps
            .into_iter()
            .filter(|c| c.len() >= 6 && drawn_shape(c, w))
            .filter(|c| !crowded || is_bar(c, w))
            .filter(|c| steps(c))
            .collect();
        if !cands.iter().any(|c| is_bar(c, w)) && boxes.is_empty() {
            continue;
        }
        cands.extend(boxes);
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

/// Inset frames: a thin white or black line drawn along the two inner sides
/// of a rectangle that sits in a corner of the image (a zoomed inset, as in
/// journal figures, at its own scale). Returns the zone to ignore (the
/// rectangle, widened by a few pixels) and a note.
pub fn find_insets(img: &GrayImage) -> Option<(Vec<bool>, String)> {
    let (w, h) = (img.w, img.h);
    let n = w * h;
    let (mn, mx) = img
        .data
        .iter()
        .fold((f32::INFINITY, f32::NEG_INFINITY), |(a, b), &v| {
            (a.min(v), b.max(v))
        });
    let range = mx - mn;
    if n == 0 || !(range > 0.0) {
        return None;
    }
    let mut zone = vec![false; n];
    let mut count = 0;
    for bright in [true, false] {
        let ext = if bright { mx } else { mn };
        let at: Vec<bool> = img
            .data
            .iter()
            .map(|&v| (v - ext).abs() <= TOL * range)
            .collect();
        for c in components(&at, w, h) {
            let (x0, y0, x1, y1) = bbox(&c, w);
            let (bw, bh) = (x1 - x0 + 1, y1 - y0 + 1);
            let area = bw * bh;
            // In a corner, allowing a narrow margin (figure frames).
            let (mx, my) = ((w / 100).max(5), (h / 100).max(5));
            let (left, top) = (x0 <= mx, y0 <= my);
            let corner_x = left || x1 + mx >= w - 1;
            let corner_y = top || y1 + my >= h - 1;
            if !(corner_x && corner_y)
                || (area as f64) < INSET_MIN * n as f64
                || (area as f64) > INSET_MAX * n as f64
                || c.len() as f64 > 0.2 * area as f64
            {
                continue;
            }
            // The inner sides: the column and row away from the image border.
            let xi = if left { x1 } else { x0 };
            let yi = if top { y1 } else { y0 };
            let near = |a: usize, b: usize| a.abs_diff(b) <= 3;
            let on_col = c
                .iter()
                .filter(|&&i| near(i % w, xi))
                .map(|&i| i / w)
                .collect::<std::collections::BTreeSet<_>>()
                .len();
            let on_row = c
                .iter()
                .filter(|&&i| near(i / w, yi))
                .map(|&i| i % w)
                .collect::<std::collections::BTreeSet<_>>()
                .len();
            if (on_col as f64) < 0.8 * bh as f64 || (on_row as f64) < 0.8 * bw as f64 {
                continue;
            }
            count += 1;
            let pad = GROW + 2;
            // From the image border to the frame, margin included.
            let (zx0, zx1) = if left {
                (0, x1 + pad)
            } else {
                (x0.saturating_sub(pad), w - 1)
            };
            let (zy0, zy1) = if top {
                (0, y1 + pad)
            } else {
                (y0.saturating_sub(pad), h - 1)
            };
            for y in zy0..=zy1.min(h - 1) {
                for x in zx0..=zx1.min(w - 1) {
                    zone[y * w + x] = true;
                }
            }
        }
    }
    if count == 0 {
        return None;
    }
    let px = zone.iter().filter(|&&b| b).count();
    Some((
        zone,
        format!(
            "{count} framed inset(s) in an image corner ignored ({:.0} % of the image): zoomed views have their own scale",
            100.0 * px as f64 / n as f64
        ),
    ))
}

/// Panel gutters of a composite figure: full-width rows or full-height
/// columns (at least 2 px) that are flat (spread within GUTTER_FLAT of the
/// range) and at the white or black extreme, with at least 15 % of the
/// image on each side. Images whose extreme grey covers most of the frame
/// (fluorescence on black, dark SEM backgrounds) never count: there an
/// empty row is background, not a gutter. Returns the number of gutters.
pub fn composite_gutters(img: &GrayImage) -> usize {
    let (w, h) = (img.w, img.h);
    if w < 32 || h < 32 {
        return 0;
    }
    let (lo, hi) = img
        .data
        .iter()
        .fold((f32::INFINITY, f32::NEG_INFINITY), |(a, b), &v| {
            (a.min(v), b.max(v))
        });
    let r = hi - lo;
    if !(r > 0.0) {
        return 0;
    }
    let frac_at = |ext: f32| {
        img.data
            .iter()
            .filter(|&&v| (v - ext).abs() <= TOL * r)
            .count() as f64
            / (w * h) as f64
    };
    let (f_lo, f_hi) = (frac_at(lo), frac_at(hi));
    let mut count = 0;
    for rows in [true, false] {
        let n = if rows { h } else { w };
        let m = if rows { w } else { h };
        let flag: Vec<Option<bool>> = (0..n)
            .map(|i| {
                let (mut a, mut b, mut s) = (f32::INFINITY, f32::NEG_INFINITY, 0f64);
                for j in 0..m {
                    let v = if rows {
                        img.data[i * w + j]
                    } else {
                        img.data[j * w + i]
                    };
                    a = a.min(v);
                    b = b.max(v);
                    s += v as f64;
                }
                let mean = (s / m as f64) as f32;
                if b - a > GUTTER_FLAT * r {
                    None
                } else if (mean - hi).abs() <= GUTTER_EXT * r {
                    Some(true)
                } else if (mean - lo).abs() <= GUTTER_EXT * r {
                    Some(false)
                } else {
                    None
                }
            })
            .collect();
        let mut i = 0;
        while i < n {
            let Some(white) = flag[i] else {
                i += 1;
                continue;
            };
            let mut j = i;
            while j < n && flag[j] == Some(white) {
                j += 1;
            }
            let side = (GUTTER_SIDE * n as f64) as usize;
            let rare = if white { f_hi } else { f_lo } <= GUTTER_MAX_EXTREME;
            if j - i >= 2 && i >= side && n - j >= side && rare {
                count += 1;
            }
            i = j;
        }
    }
    count
}

/// 8-connected components of `m`, as lists of pixel indices.
pub(crate) fn components(m: &[bool], w: usize, h: usize) -> Vec<Vec<usize>> {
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

/// A label box: a rectangle at the extreme value with text inside (holes not
/// connected to the outside of its bounding box). Returns the box with its
/// text filled in.
fn label_box(comp: &[usize], w: usize, n: usize) -> Option<Vec<usize>> {
    let (x0, y0, x1, y1) = bbox(comp, w);
    let (bw, bh) = (x1 - x0 + 1, y1 - y0 + 1);
    let area = bw * bh;
    if bw.min(bh) < BOX_MIN_SIDE || area as f64 > BOX_MAX_FRACTION * n as f64 {
        return None;
    }
    let mut on = vec![false; area];
    for &i in comp {
        on[(i / w - y0) * bw + (i % w - x0)] = true;
    }
    // Outside: flood from the bounding-box border through non-box pixels.
    let mut out = vec![false; area];
    let mut stack: Vec<usize> = (0..area)
        .filter(|&k| {
            let (x, y) = (k % bw, k / bw);
            (x == 0 || y == 0 || x == bw - 1 || y == bh - 1) && !on[k]
        })
        .collect();
    for &k in &stack {
        out[k] = true;
    }
    while let Some(k) = stack.pop() {
        let (x, y) = (k % bw, k / bw);
        let mut push = |xx: usize, yy: usize| {
            let j = yy * bw + xx;
            if !on[j] && !out[j] {
                out[j] = true;
                stack.push(j);
            }
        };
        if x > 0 {
            push(x - 1, y);
        }
        if x + 1 < bw {
            push(x + 1, y);
        }
        if y > 0 {
            push(x, y - 1);
        }
        if y + 1 < bh {
            push(x, y + 1);
        }
    }
    let holes = (0..area).filter(|&k| !on[k] && !out[k]).count();
    let filled = comp.len() + holes;
    if (filled as f64) < BOX_FILL * area as f64 || (holes as f64) < BOX_MIN_TEXT * area as f64 {
        return None;
    }
    Some(
        (0..area)
            .filter(|&k| !out[k])
            .map(|k| (y0 + k / bw) * w + x0 + k % bw)
            .collect(),
    )
}

pub(crate) fn bbox(comp: &[usize], w: usize) -> (usize, usize, usize, usize) {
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

    /// A white panel-label box with a dark letter inside, no scale bar:
    /// masked whole, letter included; the particles stay.
    #[test]
    fn masks_a_label_box_with_text() {
        let mut g = scene();
        let w = g.w;
        for y in 100..124 {
            for x in 160..190 {
                g.data[y * w + x] = 255.0;
            }
        }
        // Letter "I" (dark) inside the box.
        for y in 105..119 {
            for x in 173..177 {
                g.data[y * w + x] = 0.0;
            }
        }
        let peak = g.data[40 * w + 40];
        let note = mask_annotations(&mut g).expect("label box found");
        assert!(note.contains("white"), "{note}");
        for y in 100..124 {
            for x in 160..190 {
                let v = g.data[y * w + x];
                assert!((50.0..100.0).contains(&v), "box pixel {x},{y} = {v}");
            }
        }
        assert_eq!(g.data[40 * w + 40], peak, "particle untouched");
    }

    /// A white box without text inside is not a label box (no scale bar
    /// either): nothing masked.
    #[test]
    fn plain_white_square_is_not_a_label_box() {
        let mut g = scene();
        let w = g.w;
        for y in 100..124 {
            for x in 160..190 {
                g.data[y * w + x] = 255.0;
            }
        }
        assert!(mask_annotations(&mut g).is_none());
    }

    /// A white frame along the inner sides of a corner inset is found and
    /// its rectangle ignored; a lone bright particle is not an inset.
    #[test]
    fn finds_a_framed_corner_inset() {
        let mut g = scene();
        let w = g.w;
        assert!(find_insets(&g).is_none());
        for y in 2..=60 {
            for x in 118..=121 {
                g.data[y * w + x] = 255.0;
            }
        }
        for x in 118..w {
            for y in 58..=61 {
                g.data[y * w + x] = 255.0;
            }
        }
        let (zone, note) = find_insets(&g).expect("inset found");
        assert!(note.contains("1 framed inset"), "{note}");
        assert!(zone[10 * w + 190] && zone[w - 1]);
        assert!(!zone[100 * w + 40] && !zone[100 * w + 150]);
    }

    /// Two micrographs side by side with a white gutter: one gutter. The
    /// single micrograph, and a mostly black frame with an empty black row
    /// (fluorescence), have none.
    #[test]
    fn composite_gutters_found_only_in_figures() {
        let g = scene();
        assert_eq!(composite_gutters(&g), 0);
        let (w, h) = (g.w * 2 + 6, g.h);
        let mut data = vec![255f32; w * h];
        for y in 0..h {
            for x in 0..g.w {
                data[y * w + x] = g.data[y * g.w + x];
                data[y * w + x + g.w + 6] = g.data[y * g.w + x];
            }
        }
        assert_eq!(composite_gutters(&GrayImage { w, h, data }), 1);
        let (w, h) = (200, 150);
        let mut data = vec![0f32; w * h];
        for y in 0..h {
            if (60..70).contains(&y) {
                continue;
            }
            for x in 0..w {
                if (x / 20 + y / 20) % 5 == 0 {
                    data[y * w + x] = 200.0;
                }
            }
        }
        assert_eq!(composite_gutters(&GrayImage { w, h, data }), 0);
    }
}
