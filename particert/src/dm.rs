//! Gatan DigitalMicrograph files (.dm3, .dm4): the image and its pixel size.
//!
//! The file is a tree of tag groups. Header fields and tag descriptions are
//! big-endian; data values use the byte order given in the file header.
//! DM4 differs from DM3 only in 8-byte counts and a size field per tag.
//! The image is the largest 2D entry of `ImageList`, skipping the first (it is
//! the thumbnail whenever there are several); its pixel size is `ImageData/Calibrations/Dimension`.
//! Malformed input gives an error, never a panic.

use crate::image_io::{GrayImage, LoadedImage};
use sha2::{Digest, Sha256};
use std::path::Path;

/// A parsed tag value. Arrays keep only their position in the file.
#[derive(Debug)]
enum Val {
    Group(Vec<(String, Val)>),
    Num(f64),
    /// Array of a simple type: element type, byte offset, length.
    Arr(u64, usize, usize),
    Other,
}

struct Reader<'a> {
    b: &'a [u8],
    pos: usize,
    dm4: bool,
    little: bool,
    depth: usize,
}

const MAX_DEPTH: usize = 64;

fn elem_size(t: u64, dm4: bool) -> Option<usize> {
    Some(match t {
        2 | 4 => 2,
        3 | 5 | 6 => 4,
        7 => 8,
        8..=10 => 1,
        11 | 12 if dm4 => 8,
        _ => return None,
    })
}

impl Reader<'_> {
    fn take(&mut self, n: usize) -> Result<&[u8], String> {
        let end = self.pos.checked_add(n).filter(|&e| e <= self.b.len());
        let end = end.ok_or("truncated file")?;
        let s = &self.b[self.pos..end];
        self.pos = end;
        Ok(s)
    }
    fn u8(&mut self) -> Result<u8, String> {
        Ok(self.take(1)?[0])
    }
    fn be(&mut self, n: usize) -> Result<u64, String> {
        Ok(self.take(n)?.iter().fold(0u64, |a, &x| (a << 8) | x as u64))
    }
    /// A count or tag-description word: 4 bytes in DM3, 8 in DM4.
    fn word(&mut self) -> Result<u64, String> {
        self.be(if self.dm4 { 8 } else { 4 })
    }
    fn value(&mut self, t: u64) -> Result<f64, String> {
        let n = elem_size(t, self.dm4).ok_or_else(|| format!("unknown data type {t}"))?;
        let little = self.little;
        let s = self.take(n)?;
        Ok(scalar(s, t, little))
    }

    fn group(&mut self) -> Result<Val, String> {
        self.depth += 1;
        if self.depth > MAX_DEPTH {
            return Err("tag groups nested too deeply".into());
        }
        self.take(2)?; // sorted, open
        let n = self.word()?;
        let mut out = Vec::new();
        for _ in 0..n {
            let kind = self.u8()?;
            let len = self.be(2)? as usize;
            let name = String::from_utf8_lossy(self.take(len)?).into_owned();
            if self.dm4 {
                self.be(8)?; // total size of this tag
            }
            let v = match kind {
                20 => self.group()?,
                21 => self.data()?,
                0 => break, // end of file marker
                k => return Err(format!("unknown tag kind {k}")),
            };
            out.push((name, v));
        }
        self.depth -= 1;
        Ok(Val::Group(out))
    }

    fn data(&mut self) -> Result<Val, String> {
        if self.take(4)? != b"%%%%" {
            return Err("missing %%%% tag marker".into());
        }
        let n = self.word()? as usize;
        if n == 0 || n > 1_000_000 {
            return Err("bad tag description".into());
        }
        let mut info = Vec::with_capacity(n.min(1024));
        for _ in 0..n {
            info.push(self.word()?);
        }
        match info[0] {
            15 => {
                // struct: [15, name length, nfields, (name length, type) ...]
                let nf = *info.get(2).ok_or("bad struct")? as usize;
                for i in 0..nf {
                    let t = *info.get(4 + 2 * i).ok_or("bad struct")?;
                    self.value(t)?;
                }
                Ok(Val::Other)
            }
            18 => {
                let len = *info.get(1).ok_or("bad string")? as usize;
                self.take(len)?;
                Ok(Val::Other)
            }
            20 => {
                let et = *info.get(1).ok_or("bad array")?;
                if et == 15 {
                    // array of structs: [20, 15, name length, nfields, (nl, t)..., length]
                    let nf = *info.get(3).ok_or("bad array")? as usize;
                    let len = *info.get(4 + 2 * nf).ok_or("bad array")? as usize;
                    let mut sz = 0usize;
                    for i in 0..nf {
                        let t = *info.get(5 + 2 * i).ok_or("bad array")?;
                        sz += elem_size(t, self.dm4).ok_or("bad array")?;
                    }
                    self.take(sz.checked_mul(len).ok_or("bad array")?)?;
                    return Ok(Val::Other);
                }
                let len = *info.get(2).ok_or("bad array")? as usize;
                let sz =
                    elem_size(et, self.dm4).ok_or_else(|| format!("unknown array type {et}"))?;
                let start = self.pos;
                self.take(sz.checked_mul(len).ok_or("bad array")?)?;
                Ok(Val::Arr(et, start, len))
            }
            t => Ok(Val::Num(self.value(t)?)),
        }
    }
}

fn scalar(s: &[u8], t: u64, little: bool) -> f64 {
    let mut a = [0u8; 8];
    a[..s.len()].copy_from_slice(s);
    if !little {
        a[..s.len()].reverse();
    }
    match t {
        2 => i16::from_le_bytes([a[0], a[1]]) as f64,
        3 => i32::from_le_bytes([a[0], a[1], a[2], a[3]]) as f64,
        4 => u16::from_le_bytes([a[0], a[1]]) as f64,
        5 => u32::from_le_bytes([a[0], a[1], a[2], a[3]]) as f64,
        6 => f32::from_le_bytes([a[0], a[1], a[2], a[3]]) as f64,
        7 => f64::from_le_bytes(a),
        9 => a[0] as i8 as f64,
        11 => i64::from_le_bytes(a) as f64,
        12 => u64::from_le_bytes(a) as f64,
        _ => a[0] as f64,
    }
}

fn get<'v>(v: &'v Val, key: &str) -> Option<&'v Val> {
    match v {
        Val::Group(g) => g.iter().find(|(k, _)| k == key).map(|(_, x)| x),
        _ => None,
    }
}

fn entries(v: &Val) -> &[(String, Val)] {
    match v {
        Val::Group(g) => g,
        _ => &[],
    }
}

fn num(v: Option<&Val>) -> Option<f64> {
    match v {
        Some(Val::Num(x)) => Some(*x),
        _ => None,
    }
}

/// Units are stored as an array of UTF-16 code units.
fn text(b: &[u8], v: Option<&Val>, little: bool) -> Option<String> {
    match v {
        Some(Val::Arr(4, off, len))
        | Some(Val::Arr(10, off, len))
        | Some(Val::Arr(9, off, len)) => {
            let w = if matches!(v, Some(Val::Arr(4, ..))) {
                2
            } else {
                1
            };
            let units: Vec<u16> = (0..*len)
                .map(|i| {
                    scalar(
                        &b[off + w * i..off + w * (i + 1)],
                        if w == 2 { 4 } else { 10 },
                        little,
                    ) as u16
                })
                .collect();
            Some(String::from_utf16_lossy(&units))
        }
        _ => None,
    }
}

fn to_nm(scale: f64, unit: &str) -> Option<f64> {
    let u = unit.trim().replace(['µ', 'μ'], "u").to_lowercase();
    let f = match u.as_str() {
        "nm" => 1.0,
        "um" | "micron" | "microns" => 1e3,
        "a" | "å" | "angstrom" => 0.1,
        "pm" => 1e-3,
        "mm" => 1e6,
        "m" => 1e9,
        _ => return None,
    };
    let px = scale.abs() * f;
    (px.is_finite() && px > 0.0).then_some(px)
}

/// Decode a .dm3 or .dm4 file. `path` only names the image in messages.
pub fn decode_dm(bytes: &[u8], path: &Path, crop_bottom: usize) -> Result<LoadedImage, String> {
    let e = |m: String| format!("{}: {m}", path.display());
    let mut r = Reader {
        b: bytes,
        pos: 0,
        dm4: false,
        little: true,
        depth: 0,
    };
    let version = r.be(4).map_err(e)?;
    r.dm4 = match version {
        3 => false,
        4 => true,
        v => return Err(e(format!("not a DigitalMicrograph file (version {v})"))),
    };
    r.word().map_err(e)?; // file size
    r.little = r.be(4).map_err(e)? == 1;
    let root = r.group().map_err(e)?;

    let list = get(&root, "ImageList").ok_or_else(|| e("no ImageList".into()))?;
    let mut best: Option<(usize, usize, usize, &Val, u64, usize)> = None;
    // The first entry is the thumbnail when there is more than one.
    let all = entries(list);
    let imgs = if all.len() > 1 { &all[1..] } else { all };
    for (_, img) in imgs {
        let Some(d) = get(img, "ImageData") else {
            continue;
        };
        let Some(Val::Arr(et, off, len)) = get(d, "Data") else {
            continue;
        };
        let dims: Vec<usize> = get(d, "Dimensions")
            .map(entries)
            .unwrap_or(&[])
            .iter()
            .filter_map(|(_, v)| num(Some(v)))
            .map(|x| x as usize)
            .collect();
        if dims.len() != 2 || dims[0] * dims[1] == 0 {
            continue;
        }
        let (w, h) = (dims[0], dims[1]);
        if *len % (w * h) != 0 {
            continue;
        }
        if best.is_none_or(|b| w * h > b.0 * b.1) {
            best = Some((w, h, *off, d, *et, *len));
        }
    }
    let (w, h, off, data, et, len) = best.ok_or_else(|| {
        e(
            "no real-valued 2D image found (complex data, spectra and stacks are not supported)"
                .into(),
        )
    })?;

    let sz = elem_size(et, r.dm4).ok_or_else(|| e(format!("unsupported pixel type {et}")))?;
    let mut notes = Vec::new();
    let ch = len / (w * h);
    let px = |i: usize| scalar(&bytes[off + sz * i..off + sz * (i + 1)], et, r.little);
    let dtype = num(get(data, "DataType")).unwrap_or(0.0) as i64;
    let gray: Vec<f32> = if dtype == 23 && ch == 1 && sz == 4 {
        // RGB packed in 32-bit words
        notes.push("color image converted to luminance".to_string());
        (0..w * h)
            .map(|i| {
                let v = px(i) as u32;
                let (rr, gg, bb) = (
                    (v & 255) as f32,
                    ((v >> 8) & 255) as f32,
                    ((v >> 16) & 255) as f32,
                );
                0.299 * rr + 0.587 * gg + 0.114 * bb
            })
            .collect()
    } else if ch == 1 {
        (0..w * h).map(|i| px(i) as f32).collect()
    } else {
        return Err(e(format!(
            "{ch} values per pixel: complex or multi-channel data are not supported"
        )));
    };
    if gray.iter().any(|v| !v.is_finite()) {
        return Err(e("pixels are NaN or infinite".into()));
    }

    let mut meta_px = None;
    let mut meta_src = None;
    let cal = get(data, "Calibrations")
        .and_then(|c| get(c, "Dimension"))
        .map(entries);
    if let Some([(_, x), (_, y), ..]) = cal {
        let sx = num(get(x, "Scale"));
        let ux = text(bytes, get(x, "Units"), r.little).unwrap_or_default();
        let sy = num(get(y, "Scale"));
        if let Some(px) = sx.and_then(|s| to_nm(s, &ux)) {
            if let Some(py) = sy.and_then(|s| to_nm(s, &ux)) {
                if (px - py).abs() > 1e-3 * px {
                    notes.push(format!(
                        "non-square pixels: x {px:.4} nm, y {py:.4} nm; x is used"
                    ));
                }
            }
            meta_px = Some(px);
            meta_src = Some(format!(
                "DigitalMicrograph calibration ({} {ux})",
                sx.unwrap_or(f64::NAN)
            ));
        } else if !ux.trim().is_empty() {
            notes.push(format!(
                "pixel calibration unit '{ux}' is not a length; give --pixel-size-nm"
            ));
        }
    }

    if crop_bottom > 0 {
        notes.push(format!("{crop_bottom} bottom rows removed by user"));
    }
    let min_rows = if cfg!(test) && std::env::var_os("PARTICERT_DM_ANY_SIZE").is_some() {
        1
    } else {
        8
    };
    let rows = h.saturating_sub(crop_bottom);
    if rows < min_rows {
        return Err(e("image too small after cropping".into()));
    }
    Ok(LoadedImage {
        file_name: path
            .file_name()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_default(),
        sha256: format!("{:x}", Sha256::digest(bytes)),
        image: GrayImage {
            w,
            h: rows,
            data: gray[..rows * w].to_vec(),
        },
        metadata_pixel_size_nm: meta_px,
        metadata_source: meta_src,
        notes,
        afm_height: false,
        colour_marks: None,
    })
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// Writes a minimal DM3 or DM4 file holding one u16 image with a
    /// calibration, as DigitalMicrograph lays it out.
    pub(crate) fn write_dm(
        dm4: bool,
        w: usize,
        h: usize,
        px: &[u16],
        scale: f32,
        unit: &str,
    ) -> Vec<u8> {
        let word = |v: u64| {
            if dm4 {
                v.to_be_bytes().to_vec()
            } else {
                (v as u32).to_be_bytes().to_vec()
            }
        };
        let tag = |kind: u8, name: &str, body: Vec<u8>| {
            let mut t = vec![kind];
            t.extend((name.len() as u16).to_be_bytes());
            t.extend(name.as_bytes());
            if dm4 {
                t.extend((body.len() as u64).to_be_bytes());
            }
            t.extend(body);
            t
        };
        let group = |tags: Vec<Vec<u8>>| {
            let mut g = vec![0u8, 1];
            g.extend(word(tags.len() as u64));
            for t in tags {
                g.extend(t);
            }
            g
        };
        let data = |info: Vec<u64>, payload: Vec<u8>| {
            let mut d = b"%%%%".to_vec();
            d.extend(word(info.len() as u64));
            for i in info {
                d.extend(word(i));
            }
            d.extend(payload);
            d
        };
        let long = |v: i32| data(vec![3], v.to_le_bytes().to_vec());
        let u16s: Vec<u16> = unit.encode_utf16().collect();
        let units = data(
            vec![20, 4, u16s.len() as u64],
            u16s.iter().flat_map(|c| c.to_le_bytes()).collect(),
        );
        let dim = |s: f32| {
            group(vec![
                tag(21, "Origin", data(vec![6], 0f32.to_le_bytes().to_vec())),
                tag(21, "Scale", data(vec![6], s.to_le_bytes().to_vec())),
                tag(21, "Units", units.clone()),
            ])
        };
        let image = |w: usize, h: usize, px: &[u16]| {
            group(vec![tag(
                20,
                "ImageData",
                group(vec![
                    tag(
                        20,
                        "Calibrations",
                        group(vec![tag(
                            20,
                            "Dimension",
                            group(vec![tag(20, "", dim(scale)), tag(20, "", dim(scale))]),
                        )]),
                    ),
                    tag(
                        21,
                        "Data",
                        data(
                            vec![20, 4, px.len() as u64],
                            px.iter().flat_map(|v| v.to_le_bytes()).collect(),
                        ),
                    ),
                    tag(21, "DataType", long(10)),
                    tag(
                        20,
                        "Dimensions",
                        group(vec![
                            tag(21, "", long(w as i32)),
                            tag(21, "", long(h as i32)),
                        ]),
                    ),
                ]),
            )])
        };
        let thumb = image(2, 2, &[1, 2, 3, 4]);
        let root = group(vec![tag(
            20,
            "ImageList",
            group(vec![tag(20, "", thumb), tag(20, "", image(w, h, px))]),
        )]);
        let mut f = (if dm4 { 4u32 } else { 3u32 }).to_be_bytes().to_vec();
        f.extend(word(root.len() as u64));
        f.extend(1u32.to_be_bytes());
        f.extend(root);
        f.extend([0u8; 8]);
        f
    }

    #[test]
    fn reads_dm3_and_dm4() {
        let (w, h) = (12, 10);
        let px: Vec<u16> = (0..w * h).map(|i| i as u16 * 3).collect();
        for dm4 in [false, true] {
            let b = write_dm(dm4, w, h, &px, 0.25, "µm");
            let im = decode_dm(&b, Path::new("t.dm"), 0).unwrap();
            assert_eq!((im.image.w, im.image.h), (w, h));
            assert_eq!(im.image.data[17], 51.0);
            assert!(
                (im.metadata_pixel_size_nm.unwrap() - 250.0).abs() < 1e-6,
                "dm4={dm4}"
            );
        }
    }

    #[test]
    fn malformed_dm_never_panics() {
        let b = write_dm(true, 12, 10, &[7; 120], 1.0, "nm");
        let mut rng = crate::stats::Rng::new(5);
        for i in 0..3000 {
            let mut c = b.clone();
            if i % 3 == 0 {
                c.truncate(rng.next_u64() as usize % b.len());
            } else {
                for _ in 0..4 {
                    let k = rng.next_u64() as usize % c.len();
                    c[k] = rng.next_u64() as u8;
                }
            }
            let r = std::panic::catch_unwind(|| decode_dm(&c, Path::new("f.dm4"), 0));
            assert!(r.is_ok(), "panic on case {i}");
        }
    }
}

/// Prints what the reader finds in every .dm3/.dm4 file of PARTICERT_DM_DIR,
/// for comparison with another reader: `cargo test dm_dump -- --ignored`.
#[cfg(test)]
#[test]
#[ignore]
fn dm_dump() {
    let Ok(dir) = std::env::var("PARTICERT_DM_DIR") else {
        return;
    };
    let mut v: Vec<_> = std::fs::read_dir(dir)
        .unwrap()
        .filter_map(|e| e.ok().map(|e| e.path()))
        .collect();
    v.sort();
    for p in v.iter().filter(|p| crate::image_io::is_dm(p)) {
        let b = std::fs::read(p).unwrap();
        match decode_dm(&b, p, 0) {
            Ok(im) => {
                let s: f64 = im.image.data.iter().map(|&x| x as f64).sum();
                let wsum: f64 = im
                    .image
                    .data
                    .iter()
                    .enumerate()
                    .map(|(i, &x)| (i as f64 + 1.0) * x as f64)
                    .sum();
                println!("WSUM	{}	{}", im.file_name, wsum);
                println!(
                    "DUMP\t{}\t{}\t{}\t{}\t{}",
                    im.file_name,
                    im.image.w,
                    im.image.h,
                    s / im.image.data.len() as f64,
                    im.metadata_pixel_size_nm
                        .map_or("none".into(), |x| format!("{x}"))
                );
            }
            Err(e) => println!(
                "DUMP\t{}\tERR\t{e}",
                p.file_name().unwrap().to_string_lossy()
            ),
        }
    }
}
