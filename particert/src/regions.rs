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
}

impl Region {
    pub fn to_json(&self) -> Value {
        let mut v = json!({"crop": self.crop, "exclude": self.exclude});
        if let Some(px) = self.pixel_size_nm {
            v["pixel_size_nm"] = json!(px);
        }
        v
    }
}

fn rect(v: &Value) -> Result<Rect, String> {
    let a = v.as_array().filter(|a| a.len() == 4).ok_or("a rectangle is [x0, y0, x1, y1]")?;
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
    let obj = v.as_object().ok_or("regions file: expected an object keyed by file name")?;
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
        out.insert(name.clone(), Region { crop, exclude, pixel_size_nm });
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
        parts.push(format!("analysis region x {x0}..{x1}, y {y0}..{y1} ({w}x{h} px)"));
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
            mask[y * w + x0..y * w + x1].iter_mut().for_each(|m| *m = true);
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
            let mut all: Vec<f32> = (0..w * h).filter(|&i| !mask[i]).map(|i| img.data[i]).collect();
            let m = all.len() / 2;
            *all.select_nth_unstable_by(m, |a, b| a.partial_cmp(b).unwrap()).1
        } else {
            let m = around.len() / 2;
            *around.select_nth_unstable_by(m, |a, b| a.partial_cmp(b).unwrap()).1
        };
        for y in y0..y1 {
            img.data[y * w + x0..y * w + x1].iter_mut().for_each(|v| *v = fill);
        }
    }
    parts.push(format!(
        "{n_rect} zone(s) ignored ({:.1} % of the analysed area); objects touching them are dropped",
        100.0 * n_px as f64 / (w * h) as f64
    ));
    Ok((Some(mask), parts.join("; ")))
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
        let m = parse(r#"{"a.tif": {"crop": [10, 10, 60, 50], "exclude": [[50, 40, 70, 60]]}, "b.tif": {}}"#)
            .unwrap();
        assert_eq!(m["b.tif"], Region::default());
        let mut g = GrayImage { w: 100, h: 80, data: (0..8000).map(|i| (i % 7) as f32).collect() };
        let (mask, note) = apply(&mut g, &m["a.tif"]).unwrap();
        assert_eq!((g.w, g.h), (50, 40));
        let mask = mask.unwrap();
        // The ignored rectangle, clipped to the crop: x 40..50, y 30..40.
        assert_eq!(mask.iter().filter(|&&b| b).count(), 100);
        assert!(mask[35 * 50 + 45] && !mask[29 * 50 + 45]);
        assert!(note.contains("analysis region") && note.contains("1 zone(s)"), "{note}");
        assert!(parse(r#"{"a.tif": {"crop": [5, 5, 5, 9]}}"#).is_err());
    }
}
