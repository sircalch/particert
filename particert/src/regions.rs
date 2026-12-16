//! Analysis regions chosen by the user: per image, a rectangle to analyse
//! (the image is cropped to it, so it is an ordinary image afterwards and
//! the border correction applies to its edges) and rectangles to ignore
//! (scale bars, labels, a support film, a damaged area).
//!
//! Ignored rectangles are filled with the median of the pixels around them,
//! so they hold no objects and do not shift the intensity levels; objects
//! that touch one are dropped (their outline is unknown there) and counted.
//!
//! The regions come from a JSON file keyed by image file name, coordinates
//! in pixels of the image as stored (data bar included), end exclusive:
//!
//! ```json
//! {"sample_01.tif": {"crop": [0, 0, 1024, 700],
//!                    "exclude": [[800, 600, 1000, 690]],
//!                    "pixel_size_nm": 1.95}}
//! ```
//!
//! Manual corrections (optional, same coordinates): `"add": [[x, y, r]]`
//! marks a particle the detection missed (a circle drawn roughly around it;
//! its edge is then found as for any other particle); `"remove": [[x, y]]`
//! drops the object under each point; `"cut": [[x0, y0, x1, y1]]` separates
//! touching particles along each line; `"join": [[x0, y0, x1, y1]]` makes
//! the objects a line connects one particle (fragments of one particle).
//!
//! `pixel_size_nm` (optional) is this image's own pixel size, e.g. measured
//! on its scale bar; it takes precedence over the common value.

use crate::image_io::GrayImage;
use serde_json::{json, Value};
use std::collections::HashMap;
use std::path::Path;

/// Rectangle [x0, y0, x1, y1), end exclusive.
pub type Rect = [usize; 4];

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Region {
    pub crop: Option<Rect>,
    pub exclude: Vec<Rect>,
    pub pixel_size_nm: Option<f64>,
    pub add: Vec<[f64; 3]>,
    pub remove: Vec<[f64; 2]>,
    pub cut: Vec<[f64; 4]>,
    pub join: Vec<[f64; 4]>,
}

impl Region {
    pub fn has_edits(&self) -> bool {
        !(self.add.is_empty()
            && self.remove.is_empty()
            && self.cut.is_empty()
            && self.join.is_empty())
    }
    /// Top-left corner of the analysed area in the stored image.
    pub fn offset(&self) -> (f64, f64) {
        self.crop.map_or((0.0, 0.0), |c| (c[0] as f64, c[1] as f64))
    }
    pub fn to_json(&self) -> Value {
        let mut v = json!({"crop": self.crop, "exclude": self.exclude});
        if let Some(px) = self.pixel_size_nm {
            v["pixel_size_nm"] = json!(px);
        }
        if self.has_edits() {
            v["add"] = json!(self.add);
            v["remove"] = json!(self.remove);
            v["cut"] = json!(self.cut);
            v["join"] = json!(self.join);
        }
        v
    }
}

fn rect(v: &Value) -> Result<Rect, String> {
    let a = v
        .as_array()
        .filter(|a| a.len() == 4)
        .ok_or("a rectangle is [x0, y0, x1, y1]")?;
    let mut r = [0usize; 4];
    for (k, x) in a.iter().enumerate() {
        let f = x.as_f64().ok_or("rectangle coordinates must be numbers")?;
        if !(f >= 0.0 && f.is_finite()) {
            return Err("rectangle coordinates must be non-negative".into());
        }
        r[k] = f.round() as usize;
    }
    if r[2] <= r[0] || r[3] <= r[1] {
        return Err(format!("empty rectangle {r:?}"));
    }
    Ok(r)
}

/// Parse the regions file: image file name -> region.
pub fn parse(text: &str) -> Result<HashMap<String, Region>, String> {
    let v: Value = serde_json::from_str(text).map_err(|e| format!("regions file: {e}"))?;
    let obj = v
        .as_object()
        .ok_or("regions file: expected an object keyed by file name")?;
    let mut out = HashMap::new();
    for (name, r) in obj {
        let ctx = |e: String| format!("regions file, {name}: {e}");
        let crop = match r.get("crop") {
            None | Some(Value::Null) => None,
            Some(c) => Some(rect(c).map_err(ctx)?),
        };
        let exclude = match r.get("exclude") {
            None | Some(Value::Null) => Vec::new(),
            Some(Value::Array(a)) => a.iter().map(rect).collect::<Result<_, _>>().map_err(ctx)?,
            Some(_) => return Err(ctx("\"exclude\" must be a list of rectangles".into())),
        };
        let pixel_size_nm = match r.get("pixel_size_nm") {
            None | Some(Value::Null) => None,
            Some(v) => match v.as_f64() {
                Some(x) if x > 0.0 && x.is_finite() => Some(x),
                _ => return Err(ctx("\"pixel_size_nm\" must be a positive number".into())),
            },
        };
        let nums = |key: &str, k: usize| -> Result<Vec<Vec<f64>>, String> {
            match r.get(key) {
                None | Some(Value::Null) => Ok(Vec::new()),
                Some(Value::Array(a)) => a
                    .iter()
                    .map(|e| {
                        let v: Option<Vec<f64>> =
                            e.as_array().filter(|a| a.len() == k).and_then(|a| {
                                a.iter()
                                    .map(|x| x.as_f64().filter(|f| f.is_finite()))
                                    .collect()
                            });
                        v.ok_or_else(|| ctx(format!("each \"{key}\" entry is {k} numbers")))
                    })
                    .collect(),
                Some(_) => Err(ctx(format!("\"{key}\" must be a list"))),
            }
        };
        let add: Vec<[f64; 3]> = nums("add", 3)?
            .into_iter()
            .map(|v| [v[0], v[1], v[2].abs()])
            .collect();
        let remove = nums("remove", 2)?
            .into_iter()
            .map(|v| [v[0], v[1]])
            .collect();
        let cut = nums("cut", 4)?
            .into_iter()
            .map(|v| [v[0], v[1], v[2], v[3]])
            .collect();
        let join = nums("join", 4)?
            .into_iter()
            .map(|v| [v[0], v[1], v[2], v[3]])
            .collect();
        out.insert(
            name.clone(),
            Region {
                crop,
                exclude,
                pixel_size_nm,
                add,
                remove,
                cut,
                join,
            },
        );
    }
    Ok(out)
}

pub fn load(path: &Path) -> Result<HashMap<String, Region>, String> {
    let t = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    parse(&t)
}

/// Apply a region in place: crop, then fill the ignored rectangles. Returns
/// the ignored-pixel mask in the cropped image (None if nothing is ignored)
/// and a note.
pub fn apply(img: &mut GrayImage, r: &Region) -> Result<(Option<Vec<bool>>, String), String> {
    let mut parts = Vec::new();
    let (mut ox, mut oy) = (0usize, 0usize);
    if let Some([x0, y0, x1, y1]) = r.crop {
        let (x1, y1) = (x1.min(img.w), y1.min(img.h));
        if x1 <= x0 + 8 || y1 <= y0 + 8 {
            return Err(format!(
                "analysis region [{x0}, {y0}, {x1}, {y1}] lies outside the {}x{} image or is too small",
                img.w, img.h
            ));
        }
        let (w, h) = (x1 - x0, y1 - y0);
        let mut data = Vec::with_capacity(w * h);
        for y in y0..y1 {
            data.extend_from_slice(&img.data[y * img.w + x0..y * img.w + x1]);
        }
        *img = GrayImage { w, h, data };
        (ox, oy) = (x0, y0);
        parts.push(format!(
            "analysis region x {x0}..{x1}, y {y0}..{y1} ({w}x{h} px)"
        ));
    }
    if r.exclude.is_empty() {
        return Ok((None, parts.join("; ")));
    }
    let (w, h) = (img.w, img.h);
    let mut mask = vec![false; w * h];
    let mut n_rect = 0;
    for &[x0, y0, x1, y1] in &r.exclude {
        // To cropped coordinates, clipped.
        let (x0, x1) = (x0.saturating_sub(ox).min(w), x1.saturating_sub(ox).min(w));
        let (y0, y1) = (y0.saturating_sub(oy).min(h), y1.saturating_sub(oy).min(h));
        if x1 <= x0 || y1 <= y0 {
            continue;
        }
        n_rect += 1;
        for y in y0..y1 {
            mask[y * w + x0..y * w + x1]
                .iter_mut()
                .for_each(|m| *m = true);
        }
    }
    let n_px = mask.iter().filter(|&&m| m).count();
    if n_px == 0 {
        return Ok((None, parts.join("; ")));
    }
    if n_px * 10 > w * h * 9 {
        return Err("the ignored zones cover more than 90 % of the analysed image".into());
    }
    // Fill each ignored rectangle with the median of a 6-px frame around it.
    for &[x0, y0, x1, y1] in &r.exclude {
        let (x0, x1) = (x0.saturating_sub(ox).min(w), x1.saturating_sub(ox).min(w));
        let (y0, y1) = (y0.saturating_sub(oy).min(h), y1.saturating_sub(oy).min(h));
        if x1 <= x0 || y1 <= y0 {
            continue;
        }
        let (fx0, fy0) = (x0.saturating_sub(6), y0.saturating_sub(6));
        let (fx1, fy1) = ((x1 + 6).min(w), (y1 + 6).min(h));
        let mut around: Vec<f32> = (fy0..fy1)
            .flat_map(|y| (fx0..fx1).map(move |x| y * w + x))
            .filter(|&i| !mask[i])
            .map(|i| img.data[i])
            .collect();
        let fill = if around.is_empty() {
            let mut all: Vec<f32> = (0..w * h)
                .filter(|&i| !mask[i])
                .map(|i| img.data[i])
                .collect();
            let m = all.len() / 2;
            *all.select_nth_unstable_by(m, |a, b| a.partial_cmp(b).unwrap())
                .1
        } else {
            let m = around.len() / 2;
            *around
                .select_nth_unstable_by(m, |a, b| a.partial_cmp(b).unwrap())
                .1
        };
        for y in y0..y1 {
            img.data[y * w + x0..y * w + x1]
                .iter_mut()
                .for_each(|v| *v = fill);
        }
    }
    parts.push(format!(
        "{n_rect} zone(s) ignored ({:.1} % of the analysed area); objects touching them are dropped",
        100.0 * n_px as f64 / (w * h) as f64
    ));
    Ok((Some(mask), parts.join("; ")))
}

/// Uniform white margins (rows/columns at one grey value, the page
/// around a figure) along the image edges: the rectangle inside them, if
/// at least 2 px are trimmed on some side and most of the image remains.
pub fn auto_margins(img: &GrayImage) -> Option<Rect> {
    let (w, h) = (img.w, img.h);
    if w < 32 || h < 32 {
        return None;
    }
    let (mn, mx) = img
        .data
        .iter()
        .fold((f32::INFINITY, f32::NEG_INFINITY), |(a, b), &v| {
            (a.min(v), b.max(v))
        });
    let range = mx - mn;
    if range <= 0.0 {
        return None;
    }
    let tol = 0.02 * range;
    // A margin is at the white or black extreme of the image, uniformly.
    let uniform = |vals: &mut dyn Iterator<Item = f32>| {
        let (mut lo, mut hi) = (f32::INFINITY, f32::NEG_INFINITY);
        for v in vals {
            lo = lo.min(v);
            hi = hi.max(v);
        }
        // White only: the page around a figure. (Black uniform edges are
        // common in fluorescence and dark-field images and are left alone.)
        hi - lo <= tol && lo >= mx - 0.05 * range
    };
    let row = |y: usize, x0: usize, x1: usize| {
        uniform(&mut img.data[y * w + x0..y * w + x1].iter().copied())
    };
    let col = |x: usize, y0: usize, y1: usize| uniform(&mut (y0..y1).map(|y| img.data[y * w + x]));
    let (mut x0, mut y0, mut x1, mut y1) = (0, 0, w, h);
    // Peel sides until none changes (a margin row may hold a column of the
    // image only once the side margins are gone).
    loop {
        let before = (x0, y0, x1, y1);
        while y1 - y0 > h / 4 && row(y0, x0, x1) {
            y0 += 1;
        }
        while y1 - y0 > h / 4 && row(y1 - 1, x0, x1) {
            y1 -= 1;
        }
        while x1 - x0 > w / 4 && col(x0, y0, y1) {
            x0 += 1;
        }
        while x1 - x0 > w / 4 && col(x1 - 1, y0, y1) {
            x1 -= 1;
        }
        if (x0, y0, x1, y1) == before {
            break;
        }
    }
    let trimmed = x0.max(y0).max(w - x1).max(h - y1);
    let kept = (x1 - x0) * (y1 - y0);
    (trimmed >= 2 && kept * 2 >= w * h).then_some([x0, y0, x1, y1])
}

/// Pixels within `rad` of the segment (in analysed-image coordinates).
fn line_pixels(s: [f64; 4], off: (f64, f64), rad: f64, w: usize, h: usize) -> Vec<usize> {
    let (x0, y0, x1, y1) = (s[0] - off.0, s[1] - off.1, s[2] - off.0, s[3] - off.1);
    let len = (x1 - x0).hypot(y1 - y0);
    let steps = (len * 4.0).ceil().max(1.0) as usize;
    let r = rad.ceil() as i64;
    let mut out = Vec::new();
    for k in 0..=steps {
        let t = k as f64 / steps as f64;
        let (px, py) = (x0 + t * (x1 - x0), y0 + t * (y1 - y0));
        for dy in -r..=r {
            for dx in -r..=r {
                let (x, y) = ((px.round() as i64) + dx, (py.round() as i64) + dy);
                if x < 0 || y < 0 || x >= w as i64 || y >= h as i64 {
                    continue;
                }
                if ((x as f64 - px).powi(2) + (y as f64 - py).powi(2)).sqrt() <= rad + 0.5 {
                    out.push(y as usize * w + x as usize);
                }
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// Convex hull (counter-clockwise, monotone chain) of integer points.
fn convex_hull(pts: &[(i64, i64)]) -> Vec<(i64, i64)> {
    let mut p = pts.to_vec();
    p.sort_unstable();
    p.dedup();
    if p.len() < 3 {
        return p;
    }
    let cross = |o: (i64, i64), a: (i64, i64), b: (i64, i64)| {
        (a.0 - o.0) * (b.1 - o.1) - (a.1 - o.1) * (b.0 - o.0)
    };
    let mut hull: Vec<(i64, i64)> = Vec::new();
    for pass in 0..2 {
        let start = hull.len();
        let iter: Box<dyn Iterator<Item = &(i64, i64)>> = if pass == 0 {
            Box::new(p.iter())
        } else {
            Box::new(p.iter().rev())
        };
        for &q in iter {
            while hull.len() >= start + 2
                && cross(hull[hull.len() - 2], hull[hull.len() - 1], q) <= 0
            {
                hull.pop();
            }
            hull.push(q);
        }
        hull.pop();
    }
    hull
}

fn inside_hull(hull: &[(i64, i64)], x: i64, y: i64) -> bool {
    (0..hull.len()).all(|k| {
        let (a, b) = (hull[k], hull[(k + 1) % hull.len()]);
        (b.0 - a.0) * (y - a.1) - (b.1 - a.1) * (x - a.0) >= 0
    })
}

/// Label at a point, or the nearest one within 4 px.
fn label_at(lab: &[u32], w: usize, h: usize, x: f64, y: f64) -> u32 {
    let (cx, cy) = (x.round() as i64, y.round() as i64);
    let mut best = (0u32, i64::MAX);
    for dy in -4i64..=4 {
        for dx in -4i64..=4 {
            let (xx, yy) = (cx + dx, cy + dy);
            if xx < 0 || yy < 0 || xx >= w as i64 || yy >= h as i64 {
                continue;
            }
            let l = lab[yy as usize * w + xx as usize];
            let d = dx * dx + dy * dy;
            if l > 0 && d < best.1 {
                best = (l, d);
            }
        }
    }
    best.0
}

/// Outcome of the manual corrections on the label image.
pub struct Edits {
    pub n_added: usize,
    /// Labels (index 1..=n) the user removed.
    pub removed: Vec<bool>,
    pub n_removed: usize,
    pub n_cut: usize,
    pub n_joined: usize,
}

/// Apply the manual corrections to the labels (and, for joins, paint the
/// connecting line at the particle level `fg` into the image, so that the
/// contour can grow across it). May create new labels: returns the new n.
pub fn edit_labels(
    r: &Region,
    lab: &mut [u32],
    n: usize,
    img: &mut GrayImage,
    fg: f32,
) -> (usize, Edits) {
    let (w, h) = (img.w, img.h);
    let off = r.offset();
    let mut n = n;
    let (mut n_cut, mut n_joined, mut n_added) = (0, 0, 0);
    // Added particles: the drawn disc becomes a new object (replacing what
    // was there); the local edge search then finds its outline.
    for &[cx, cy, r] in &r.add {
        let (cx, cy) = (cx - off.0, cy - off.1);
        if r < 1.0 {
            continue;
        }
        let x0 = (cx - r).floor().max(0.0) as usize;
        let y0 = (cy - r).floor().max(0.0) as usize;
        let x1 = ((cx + r).ceil().max(0.0) as usize).min(w - 1);
        let y1 = ((cy + r).ceil().max(0.0) as usize).min(h - 1);
        let new = (n + 1) as u32;
        let mut any = false;
        for y in y0..=y1 {
            for x in x0..=x1 {
                if (x as f64 - cx).hypot(y as f64 - cy) <= r {
                    lab[y * w + x] = new;
                    any = true;
                }
            }
        }
        if any {
            n += 1;
            n_added += 1;
        }
    }
    // Joins: all labels the line meets become one; the line joins them.
    for &s in &r.join {
        let line = line_pixels(s, off, 1.0, w, h);
        let mut hit: Vec<u32> = line.iter().map(|&i| lab[i]).filter(|&l| l > 0).collect();
        hit.sort_unstable();
        hit.dedup();
        if hit.len() < 2 {
            continue;
        }
        let keep = hit[0];
        for v in lab.iter_mut() {
            if *v > 0 && hit.binary_search(v).is_ok() {
                *v = keep;
            }
        }
        // The fragments of one particle: fill their convex hull (gap pixels
        // join the particle and take the particle level in the image).
        let pts: Vec<(i64, i64)> = (0..w * h)
            .filter(|&i| lab[i] == keep)
            .map(|i| ((i % w) as i64, (i / w) as i64))
            .collect();
        let hull = convex_hull(&pts);
        if hull.len() >= 3 {
            let (x0, x1) = (
                pts.iter().map(|p| p.0).min().unwrap(),
                pts.iter().map(|p| p.0).max().unwrap(),
            );
            let (y0, y1) = (
                pts.iter().map(|p| p.1).min().unwrap(),
                pts.iter().map(|p| p.1).max().unwrap(),
            );
            for y in y0..=y1 {
                for x in x0..=x1 {
                    let i = y as usize * w + x as usize;
                    if lab[i] == 0 && inside_hull(&hull, x, y) {
                        lab[i] = keep;
                        img.data[i] = fg;
                    }
                }
            }
        }
        n_joined += hit.len() - 1;
    }
    // Cuts: clear the line inside the object and split it into its pieces.
    for &s in &r.cut {
        let line = line_pixels(s, off, 1.0, w, h);
        let mut hit: Vec<u32> = line.iter().map(|&i| lab[i]).filter(|&l| l > 0).collect();
        hit.sort_unstable();
        hit.dedup();
        for &i in &line {
            lab[i] = 0;
        }
        for l in hit {
            let pix: Vec<usize> = (0..w * h).filter(|&i| lab[i] == l).collect();
            let mut seen = vec![false; pix.len()];
            let index: std::collections::HashMap<usize, usize> =
                pix.iter().enumerate().map(|(k, &i)| (i, k)).collect();
            let mut first = true;
            for start in 0..pix.len() {
                if seen[start] {
                    continue;
                }
                let new = if first {
                    l
                } else {
                    n += 1;
                    n as u32
                };
                if !first {
                    n_cut += 1;
                }
                first = false;
                let mut stack = vec![start];
                seen[start] = true;
                while let Some(k) = stack.pop() {
                    let i = pix[k];
                    lab[i] = new;
                    let (x, y) = ((i % w) as i64, (i / w) as i64);
                    for dy in -1..=1 {
                        for dx in -1..=1 {
                            let (xx, yy) = (x + dx, y + dy);
                            if xx < 0 || yy < 0 || xx >= w as i64 || yy >= h as i64 {
                                continue;
                            }
                            if let Some(&kk) = index.get(&(yy as usize * w + xx as usize)) {
                                if !seen[kk] {
                                    seen[kk] = true;
                                    stack.push(kk);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    let mut removed = vec![false; n + 1];
    let mut n_removed = 0;
    for &[x, y] in &r.remove {
        let l = label_at(lab, w, h, x - off.0, y - off.1) as usize;
        if l > 0 && !removed[l] {
            removed[l] = true;
            n_removed += 1;
        }
    }
    (
        n,
        Edits {
            n_added,
            removed,
            n_removed,
            n_cut,
            n_joined,
        },
    )
}

/// Labels (1..=n) with a pixel within 1 px of an ignored pixel.
pub fn touching(mask: &[bool], pix: &[Vec<usize>], w: usize, h: usize) -> Vec<bool> {
    let near = |i: usize| {
        let (x, y) = (i % w, i / w);
        (y.saturating_sub(1)..=(y + 1).min(h - 1))
            .any(|yy| (x.saturating_sub(1)..=(x + 1).min(w - 1)).any(|xx| mask[yy * w + xx]))
    };
    pix.iter().map(|p| p.iter().any(|&i| near(i))).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_and_applies() {
        let m = parse(
            r#"{"a.tif": {"crop": [10, 10, 60, 50], "exclude": [[50, 40, 70, 60]]}, "b.tif": {}}"#,
        )
        .unwrap();
        assert_eq!(m["b.tif"], Region::default());
        let mut g = GrayImage {
            w: 100,
            h: 80,
            data: (0..8000).map(|i| (i % 7) as f32).collect(),
        };
        let (mask, note) = apply(&mut g, &m["a.tif"]).unwrap();
        assert_eq!((g.w, g.h), (50, 40));
        let mask = mask.unwrap();
        // The ignored rectangle, clipped to the crop: x 40..50, y 30..40.
        assert_eq!(mask.iter().filter(|&&b| b).count(), 100);
        assert!(mask[35 * 50 + 45] && !mask[29 * 50 + 45]);
        assert!(
            note.contains("analysis region") && note.contains("1 zone(s)"),
            "{note}"
        );
        assert!(parse(r#"{"a.tif": {"crop": [5, 5, 5, 9]}}"#).is_err());
    }

    #[test]
    fn cut_join_remove() {
        // Two touching squares (label 1), one square in two halves (2, 3),
        // and a lone square (4).
        let (w, h) = (60, 20);
        let mut lab = vec![0u32; w * h];
        for y in 5..15 {
            for x in 2..22 {
                lab[y * w + x] = 1;
            }
            for x in 26..31 {
                lab[y * w + x] = 2;
            }
            for x in 33..38 {
                lab[y * w + x] = 3;
            }
            for x in 45..55 {
                lab[y * w + x] = 4;
            }
        }
        let mut img = GrayImage {
            w,
            h,
            data: vec![0.0; w * h],
        };
        let r = parse(r#"{"a": {"cut": [[12, 0, 12, 19]], "join": [[28, 10, 35, 10]], "remove": [[50, 10]]}}"#)
            .unwrap()
            .remove("a")
            .unwrap();
        let (n, e) = edit_labels(&r, &mut lab, 4, &mut img, 1.0);
        assert_eq!((n, e.n_cut, e.n_joined, e.n_removed), (5, 1, 1, 1));
        assert!(e.removed[4] && !e.removed[1]);
        assert_ne!(lab[10 * w + 5], lab[10 * w + 18]);
        assert_eq!(lab[10 * w + 27], lab[10 * w + 36]);
        assert_eq!(img.data[10 * w + 32], 1.0);
    }
}
