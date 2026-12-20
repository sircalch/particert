//! Atomic force microscopy (AFM) height images.
//!
//! Native files carry calibrated heights and the scan size, so no scale bar
//! is needed:
//! * Gwyddion `.gwy` (any instrument, after opening in Gwyddion);
//! * Igor binary wave `.ibw` (Asylum Research / Oxford Instruments);
//! * Bruker/Veeco Nanoscope `.spm`, `.000`, `.001`, … (version 5 and later).
//!
//! The height channel is read in nm and the pixel size from the scan size.
//! [`level`] removes the sample tilt and the line-to-line offsets of the
//! scan with the particles masked out, so that the background is flat at
//! zero height and a particle's height is its maximum.

use crate::image_io::{GrayImage, LoadedImage};
use sha2::{Digest, Sha256};
use std::path::Path;

/// File extensions read as AFM data (lower case). Nanoscope files are also
/// recognised by content (their extension is often a number).
pub const AFM_EXTENSIONS: &[&str] = &["gwy", "ibw", "spm"];

/// What was read from an AFM file.
pub struct AfmData {
    pub w: usize,
    pub h: usize,
    /// Height in nm, row-major, top row first.
    pub z_nm: Vec<f32>,
    pub pixel_size_nm: f64,
    pub channel: String,
    pub format: &'static str,
}

fn is_nanoscope(b: &[u8]) -> bool {
    b.starts_with(b"\\*File list") || b.starts_with(b"?*File list")
}

/// An AFM file, by extension or (Nanoscope) by its first bytes.
pub fn is_afm(path: &Path, head: &[u8]) -> bool {
    let ext = path
        .extension()
        .map(|e| e.to_string_lossy().to_lowercase())
        .unwrap_or_default();
    AFM_EXTENSIONS.contains(&ext.as_str()) || is_nanoscope(head)
}

/// Words that name the topography channel, best first.
const HEIGHT_WORDS: &[&str] = &[
    "height",
    "topograph",
    "zsensor",
    "z sensor",
    "z-axis",
    "z axis",
];

fn height_rank(name: &str) -> usize {
    let n = name.to_lowercase();
    HEIGHT_WORDS
        .iter()
        .position(|k| n.contains(k))
        .unwrap_or(HEIGHT_WORDS.len())
}

/// Decode an AFM file into a [`LoadedImage`] (data in nm).
pub fn decode_afm(bytes: &[u8], path: &Path) -> Result<LoadedImage, String> {
    let e = |m: String| format!("{}: {m}", path.display());
    let d = if bytes.starts_with(b"GWYP") {
        read_gwy(bytes).map_err(e)?
    } else if is_nanoscope(bytes) {
        read_nanoscope(bytes).map_err(e)?
    } else if path
        .extension()
        .is_some_and(|x| x.to_string_lossy().eq_ignore_ascii_case("ibw"))
    {
        read_ibw(bytes).map_err(e)?
    } else {
        return Err(e("not a Gwyddion, Igor (.ibw) or Nanoscope AFM file".into()));
    };
    if d.w < 8 || d.h < 8 || d.z_nm.len() != d.w * d.h {
        return Err(e(format!(
            "AFM image too small or inconsistent ({}x{})",
            d.w, d.h
        )));
    }
    if d.z_nm.iter().any(|v| !v.is_finite()) {
        return Err(e("AFM height data contain NaN or infinite values".into()));
    }
    if !(d.pixel_size_nm.is_finite() && d.pixel_size_nm > 0.0) {
        return Err(e("AFM file has no valid scan size".into()));
    }
    Ok(LoadedImage {
        file_name: path
            .file_name()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_default(),
        sha256: format!("{:x}", Sha256::digest(bytes)),
        image: GrayImage {
            w: d.w,
            h: d.h,
            data: d.z_nm,
        },
        metadata_pixel_size_nm: Some(d.pixel_size_nm),
        metadata_source: Some(format!("{} scan size", d.format)),
        notes: vec![format!(
            "AFM {} file: channel '{}' read as height in nm",
            d.format, d.channel
        )],
        afm_height: true,
        colour_marks: None,
    })
}

fn to_nm(unit: &str) -> Option<f64> {
    let u = unit.trim();
    Some(match u {
        "m" => 1e9,
        "mm" => 1e6,
        "um" | "µm" | "μm" | "~m" => 1e3,
        "nm" => 1.0,
        "pm" => 1e-3,
        "A" | "Å" => 0.1,
        _ => return None,
    })
}

// ---------------------------------------------------------------- Gwyddion

#[derive(Debug)]
enum GVal {
    Num(f64),
    Str(String),
    Obj(String, Vec<(String, GVal)>),
    Doubles(Vec<f64>),
    Other,
}

struct GReader<'a> {
    b: &'a [u8],
    pos: usize,
    depth: usize,
}

impl GReader<'_> {
    fn take(&mut self, n: usize) -> Result<&[u8], String> {
        let end = self.pos.checked_add(n).filter(|&e| e <= self.b.len());
        let end = end.ok_or("truncated Gwyddion file")?;
        let s = &self.b[self.pos..end];
        self.pos = end;
        Ok(s)
    }
    fn cstr(&mut self) -> Result<String, String> {
        let rest = &self.b[self.pos.min(self.b.len())..];
        let n = rest
            .iter()
            .position(|&c| c == 0)
            .ok_or("truncated Gwyddion file")?;
        let s = String::from_utf8_lossy(&rest[..n]).into_owned();
        self.pos += n + 1;
        Ok(s)
    }
    fn u32(&mut self) -> Result<usize, String> {
        Ok(u32::from_le_bytes(self.take(4)?.try_into().unwrap()) as usize)
    }
    fn object(&mut self) -> Result<GVal, String> {
        self.depth += 1;
        if self.depth > 64 {
            return Err("Gwyddion file nested too deeply".into());
        }
        let name = self.cstr()?;
        let size = self.u32()?;
        let end = self.pos.checked_add(size).filter(|&e| e <= self.b.len());
        let end = end.ok_or("truncated Gwyddion object")?;
        let mut comps = Vec::new();
        while self.pos < end {
            let key = self.cstr()?;
            let t = self.take(1)?[0];
            let v = self.value(t)?;
            comps.push((key, v));
        }
        self.pos = end;
        self.depth -= 1;
        Ok(GVal::Obj(name, comps))
    }
    fn value(&mut self, t: u8) -> Result<GVal, String> {
        Ok(match t {
            b'b' | b'c' => GVal::Num(self.take(1)?[0] as f64),
            b'i' => GVal::Num(i32::from_le_bytes(self.take(4)?.try_into().unwrap()) as f64),
            b'q' => GVal::Num(i64::from_le_bytes(self.take(8)?.try_into().unwrap()) as f64),
            b'd' => GVal::Num(f64::from_le_bytes(self.take(8)?.try_into().unwrap())),
            b's' => GVal::Str(self.cstr()?),
            b'o' => self.object()?,
            b'C' => {
                let n = self.u32()?;
                self.take(n)?;
                GVal::Other
            }
            b'I' => {
                let n = self.u32()?;
                self.take(n.checked_mul(4).ok_or("bad array")?)?;
                GVal::Other
            }
            b'Q' => {
                let n = self.u32()?;
                self.take(n.checked_mul(8).ok_or("bad array")?)?;
                GVal::Other
            }
            b'D' => {
                let n = self.u32()?;
                let s = self.take(n.checked_mul(8).ok_or("bad array")?)?;
                GVal::Doubles(
                    s.as_chunks::<8>()
                        .0
                        .iter()
                        .map(|c| f64::from_le_bytes(*c))
                        .collect(),
                )
            }
            b'S' => {
                let n = self.u32()?;
                for _ in 0..n {
                    self.cstr()?;
                }
                GVal::Other
            }
            b'O' => {
                let n = self.u32()?;
                for _ in 0..n {
                    self.object()?;
                }
                GVal::Other
            }
            t => return Err(format!("unknown Gwyddion component type '{}'", t as char)),
        })
    }
}

fn gget<'a>(comps: &'a [(String, GVal)], k: &str) -> Option<&'a GVal> {
    comps.iter().find(|(n, _)| n == k).map(|(_, v)| v)
}

fn gnum(comps: &[(String, GVal)], k: &str) -> Option<f64> {
    match gget(comps, k)? {
        GVal::Num(v) => Some(*v),
        _ => None,
    }
}

fn gunit(comps: &[(String, GVal)], k: &str) -> String {
    match gget(comps, k) {
        Some(GVal::Obj(_, u)) => match gget(u, "unitstr") {
            Some(GVal::Str(s)) => s.clone(),
            _ => String::new(),
        },
        _ => String::new(),
    }
}

#[allow(clippy::type_complexity)]
fn read_gwy(b: &[u8]) -> Result<AfmData, String> {
    let mut r = GReader {
        b,
        pos: 4,
        depth: 0,
    };
    let GVal::Obj(_, top) = r.object()? else {
        return Err("no Gwyddion container".into());
    };
    // Channels are "/N/data", titled by "/N/data/title".
    let mut best: Option<(usize, usize, String, &Vec<(String, GVal)>)> = None;
    for (k, v) in &top {
        let Some(num) = k
            .strip_prefix('/')
            .and_then(|s| s.strip_suffix("/data"))
            .and_then(|s| s.parse::<usize>().ok())
        else {
            continue;
        };
        let GVal::Obj(cls, f) = v else { continue };
        if cls != "GwyDataField" {
            continue;
        }
        let title = match gget(&top, &format!("/{num}/data/title")) {
            Some(GVal::Str(s)) => s.clone(),
            _ => format!("channel {num}"),
        };
        let unit_ok = gunit(f, "si_unit_z") == "m";
        let rank = height_rank(&title) + if unit_ok { 0 } else { 100 };
        if best.as_ref().is_none_or(|b| (rank, num) < (b.0, b.1)) {
            best = Some((rank, num, title, f));
        }
    }
    let (rank, _, title, f) = best.ok_or("no data channel in Gwyddion file")?;
    if rank >= 100 {
        return Err(format!(
            "Gwyddion channel '{title}' is not a height (z unit is not metres)"
        ));
    }
    let w = gnum(f, "xres").ok_or("Gwyddion field without xres")? as usize;
    let h = gnum(f, "yres").ok_or("Gwyddion field without yres")? as usize;
    let xreal = gnum(f, "xreal").ok_or("Gwyddion field without xreal")?;
    let xy = gunit(f, "si_unit_xy");
    let fxy = if xy.is_empty() {
        1e9
    } else {
        to_nm(&xy).ok_or(format!("lateral unit '{xy}'"))?
    };
    let Some(GVal::Doubles(z)) = gget(f, "data") else {
        return Err("Gwyddion field without data".into());
    };
    Ok(AfmData {
        w,
        h,
        z_nm: z.iter().map(|v| (v * 1e9) as f32).collect(),
        pixel_size_nm: xreal * fxy / w.max(1) as f64,
        channel: title,
        format: "Gwyddion",
    })
}

// ---------------------------------------------------------------- Igor IBW

#[allow(clippy::type_complexity)]
fn read_ibw(b: &[u8]) -> Result<AfmData, String> {
    if b.len() < 384 {
        return Err("too short for an Igor binary wave".into());
    }
    let v_le = i16::from_le_bytes([b[0], b[1]]);
    let le = (1..=5).contains(&v_le);
    let i16_at = |o: usize| {
        let s = [b[o], b[o + 1]];
        if le {
            i16::from_le_bytes(s)
        } else {
            i16::from_be_bytes(s)
        }
    };
    let i32_at = |o: usize| {
        let s: [u8; 4] = b[o..o + 4].try_into().unwrap();
        if le {
            i32::from_le_bytes(s)
        } else {
            i32::from_be_bytes(s)
        }
    };
    let f64_at = |o: usize| {
        let s: [u8; 8] = b[o..o + 8].try_into().unwrap();
        if le {
            f64::from_le_bytes(s)
        } else {
            f64::from_be_bytes(s)
        }
    };
    if i16_at(0) != 5 {
        return Err(format!(
            "Igor binary wave version {} (only version 5, as written by Asylum, is read)",
            i16_at(0)
        ));
    }
    let wh = 64usize;
    let wfm_size = i32_at(4).max(0) as usize;
    let formula = i32_at(8).max(0) as usize;
    let note = i32_at(12).max(0) as usize;
    let data_eunits = i32_at(16).max(0) as usize;
    let dim_eunits: Vec<usize> = (0..4).map(|k| i32_at(20 + 4 * k).max(0) as usize).collect();
    let dim_labels: Vec<usize> = (0..4).map(|k| i32_at(36 + 4 * k).max(0) as usize).collect();
    let typ = i16_at(wh + 16);
    let nd: Vec<usize> = (0..4)
        .map(|k| i32_at(wh + 68 + 4 * k).max(0) as usize)
        .collect();
    let sfa: Vec<f64> = (0..4).map(|k| f64_at(wh + 84 + 8 * k)).collect();
    let cstr = |s: &[u8]| {
        let n = s.iter().position(|&c| c == 0).unwrap_or(s.len());
        String::from_utf8_lossy(&s[..n]).trim().to_string()
    };
    let data_units = cstr(&b[wh + 148..wh + 152]);
    let x_units = cstr(&b[wh + 152..wh + 156]);
    let (nx, ny) = (nd[0], nd[1]);
    let nl = nd[2].max(1);
    if nx == 0 || ny == 0 {
        return Err("the Igor wave is not an image".into());
    }
    let (bpp, read): (usize, fn(&[u8], bool) -> f64) = match typ & !0x01 {
        2 => (4, |s, le| {
            let a: [u8; 4] = s.try_into().unwrap();
            (if le {
                f32::from_le_bytes(a)
            } else {
                f32::from_be_bytes(a)
            }) as f64
        }),
        4 => (8, |s, le| {
            let a: [u8; 8] = s.try_into().unwrap();
            if le {
                f64::from_le_bytes(a)
            } else {
                f64::from_be_bytes(a)
            }
        }),
        0x10 => (2, |s, le| {
            let a: [u8; 2] = s.try_into().unwrap();
            (if le {
                i16::from_le_bytes(a)
            } else {
                i16::from_be_bytes(a)
            }) as f64
        }),
        0x20 => (4, |s, le| {
            let a: [u8; 4] = s.try_into().unwrap();
            (if le {
                i32::from_le_bytes(a)
            } else {
                i32::from_be_bytes(a)
            }) as f64
        }),
        t => return Err(format!("Igor data type {t} not supported")),
    };
    let npix = nx * ny;
    let d0 = wh + 320;
    let dlen = npix
        .checked_mul(nl)
        .and_then(|n| n.checked_mul(bpp))
        .ok_or("Igor wave too large")?;
    if b.len() < d0 + dlen {
        return Err("truncated Igor binary wave".into());
    }
    // Layer names: the dimension labels of the third dimension, 32 bytes
    // each, the first naming the dimension itself.
    let wave_end = 64 + wfm_size;
    let mut o = wave_end + formula + note + data_eunits + dim_eunits.iter().sum::<usize>();
    o += dim_labels[0] + dim_labels[1];
    let names: Vec<String> = (0..nl)
        .map(|k| {
            let s = o + 32 * (k + 1);
            if dim_labels[2] >= 32 * (k + 2) && s + 32 <= b.len() {
                cstr(&b[s..s + 32])
            } else {
                format!("layer {k}")
            }
        })
        .collect();
    let layer = (0..nl)
        .min_by_key(|&k| (height_rank(&names[k]), k))
        .unwrap_or(0);
    if height_rank(&names[layer]) == HEIGHT_WORDS.len() && nl > 1 {
        return Err(format!(
            "no height channel among the Igor wave layers ({})",
            names.join(", ")
        ));
    }
    let fz = match data_units.as_str() {
        "" => 1e9,
        u => to_nm(u).ok_or(format!("height unit '{u}'"))?,
    };
    let fxy = match x_units.as_str() {
        "" => 1e9,
        u => to_nm(u).ok_or(format!("lateral unit '{u}'"))?,
    };
    let mut z = vec![0f32; npix];
    let base = d0 + layer * npix * bpp;
    // Column-major (x fastest), y upwards: flip to top row first.
    for y in 0..ny {
        for x in 0..nx {
            let s = base + (x + nx * y) * bpp;
            z[(ny - 1 - y) * nx + x] = (read(&b[s..s + bpp], le) * fz) as f32;
        }
    }
    Ok(AfmData {
        w: nx,
        h: ny,
        z_nm: z,
        pixel_size_nm: sfa[0].abs() * fxy,
        channel: names[layer].clone(),
        format: "Igor binary wave (Asylum)",
    })
}

// ------------------------------------------------------------- Nanoscope

/// Value after "Key:" on a Nanoscope header line.
fn ns_val<'a>(sec: &'a [&'a str], key: &str) -> Option<&'a str> {
    sec.iter().find_map(|l| {
        let l = l.trim_start_matches(['\\', '?']);
        let k = l.get(..key.len())?;
        let rest = l[key.len()..].trim_start();
        (k.eq_ignore_ascii_case(key) && rest.starts_with(':')).then(|| rest[1..].trim())
    })
}

/// "Z scale" style values: `V [Sens. Zsens] (0.00671 V/LSB) 440.0 V`.
/// Returns (sensitivity keyword, full-range value, full-range unit).
fn ns_scale(v: &str) -> Option<(Option<String>, f64, String)> {
    let kw = v
        .split_once('[')
        .and_then(|(_, r)| r.split_once(']'))
        .map(|(k, _)| k.trim().to_string());
    let tail = v.rsplit_once(')').map(|(_, t)| t).unwrap_or(v);
    let mut it = tail.split_whitespace();
    let num = it.find_map(|t| t.parse::<f64>().ok())?;
    let unit = it.next().unwrap_or("").to_string();
    Some((kw, num, unit))
}

fn read_nanoscope(b: &[u8]) -> Result<AfmData, String> {
    let end = b
        .windows(14)
        .position(|w| w.eq_ignore_ascii_case(b"\\*File list end"[..14].as_ref()))
        .unwrap_or(b.len().min(1 << 20));
    let text = String::from_utf8_lossy(&b[..end]).replace('\r', "");
    let lines: Vec<&str> = text.lines().collect();
    // Sections start with "\*".
    let mut secs: Vec<(String, Vec<&str>)> = Vec::new();
    for l in &lines {
        if let Some(n) = l.strip_prefix("\\*") {
            secs.push((n.trim().to_string(), Vec::new()));
        } else if let Some(s) = secs.last_mut() {
            s.1.push(l);
        }
    }
    let scanner: Vec<&str> = secs
        .iter()
        .filter(|(n, _)| !n.eq_ignore_ascii_case("Ciao image list"))
        .flat_map(|(_, l)| l.iter().copied())
        .collect();
    let sens = |kw: &str| -> Option<(f64, String)> {
        // "\@Sens. Zsens: V 23.6 nm/V"
        scanner.iter().find_map(|l| {
            let l = l.trim_start_matches('\\').trim_start_matches('@');
            let (k, v) = l.split_once(':')?;
            if !k.trim().eq_ignore_ascii_case(kw) {
                return None;
            }
            let mut it = v
                .split_whitespace()
                .skip_while(|t| t.parse::<f64>().is_err());
            let num = it.next()?.parse::<f64>().ok()?;
            Some((num, it.next().unwrap_or("").to_string()))
        })
    };
    let mut best: Option<(usize, String, &Vec<&str>)> = None;
    for (n, sec) in &secs {
        if !n.eq_ignore_ascii_case("Ciao image list") {
            continue;
        }
        let name = ns_val(sec, "@2:Image Data")
            .and_then(|v| v.split('"').nth(1).map(|s| s.to_string()))
            .or_else(|| ns_val(sec, "Image Data").map(|s| s.to_string()))
            .unwrap_or_else(|| "image".into());
        let r = height_rank(&name);
        if best.as_ref().is_none_or(|b| r < b.0) {
            best = Some((r, name, sec));
        }
    }
    let (rank, name, sec) = best.ok_or("no image in the Nanoscope file")?;
    if rank == HEIGHT_WORDS.len() {
        return Err(format!(
            "no height channel in the Nanoscope file (first: '{name}')"
        ));
    }
    let num = |k: &str| -> Result<usize, String> {
        ns_val(sec, k)
            .and_then(|v| v.split_whitespace().next()?.parse::<usize>().ok())
            .ok_or(format!("Nanoscope header without '{k}'"))
    };
    let off = num("Data offset")?;
    let w = num("Samps/line")?;
    let h = num("Number of lines")?;
    let bpp = ns_val(sec, "Bytes/pixel")
        .and_then(|v| v.split_whitespace().next()?.parse::<usize>().ok())
        .unwrap_or(2);
    if bpp != 2 && bpp != 4 {
        return Err(format!("Nanoscope data with {bpp} bytes per pixel"));
    }
    // Scan size: "5 5 ~m" or "5000 nm" (in this section or the scan list).
    let ss = ns_val(sec, "Scan Size")
        .or_else(|| ns_val(&scanner, "Scan Size"))
        .ok_or("Nanoscope header without scan size")?;
    let toks: Vec<&str> = ss.split_whitespace().collect();
    let sx = toks
        .first()
        .and_then(|t| t.parse::<f64>().ok())
        .ok_or("bad scan size")?;
    let unit = toks.last().copied().unwrap_or("nm");
    let fxy = to_nm(unit).ok_or(format!("scan size unit '{unit}'"))?;
    // Height: raw * (full range / 2^(8 bpp)) * sensitivity.
    let zs = ns_val(sec, "@2:Z scale")
        .or_else(|| ns_val(sec, "Z scale"))
        .ok_or("Nanoscope header without Z scale")?;
    let (kw, full, funit) = ns_scale(zs).ok_or("bad Z scale")?;
    let per_lsb = full / 2f64.powi(8 * bpp as i32);
    let fz = if let Some(f) = to_nm(&funit) {
        per_lsb * f
    } else {
        let kw = kw.ok_or("Z scale without sensitivity")?;
        let (s, su) = sens(&kw).ok_or(format!("no '{kw}' in the Nanoscope header"))?;
        let su = su.split('/').next().unwrap_or("nm");
        per_lsb * s * to_nm(su).ok_or(format!("sensitivity unit '{su}'"))?
    };
    let n = w * h;
    let need = off
        .checked_add(n.checked_mul(bpp).ok_or("too large")?)
        .ok_or("too large")?;
    if b.len() < need {
        return Err("truncated Nanoscope data".into());
    }
    let mut z = vec![0f32; n];
    for i in 0..n {
        let s = off + i * bpp;
        let raw = if bpp == 2 {
            i16::from_le_bytes([b[s], b[s + 1]]) as f64
        } else {
            i32::from_le_bytes(b[s..s + 4].try_into().unwrap()) as f64
        };
        // Stored bottom line first.
        let (x, y) = (i % w, i / w);
        z[(h - 1 - y) * w + x] = (raw * fz) as f32;
    }
    Ok(AfmData {
        w,
        h,
        z_nm: z,
        pixel_size_nm: sx * fxy / w as f64,
        channel: name,
        format: "Nanoscope",
    })
}

// ---------------------------------------------------------------- levelling

fn median(v: &mut [f32]) -> f32 {
    if v.is_empty() {
        return 0.0;
    }
    let k = v.len() / 2;
    *v.select_nth_unstable_by(k, |a, b| a.total_cmp(b)).1
}

/// Least-squares plane through the pixels where `use_px` is true.
fn plane(d: &[f32], w: usize, use_px: &[bool]) -> (f64, f64, f64) {
    let (mut s, mut sx, mut sy, mut sxx, mut syy, mut sxy) = (0f64, 0f64, 0f64, 0f64, 0f64, 0f64);
    let (mut sz, mut sxz, mut syz) = (0f64, 0f64, 0f64);
    for (i, &v) in d.iter().enumerate() {
        if !use_px[i] {
            continue;
        }
        let (x, y, z) = ((i % w) as f64, (i / w) as f64, v as f64);
        s += 1.0;
        sx += x;
        sy += y;
        sxx += x * x;
        syy += y * y;
        sxy += x * y;
        sz += z;
        sxz += x * z;
        syz += y * z;
    }
    if s < 3.0 {
        return (0.0, 0.0, 0.0);
    }
    // Centred normal equations.
    let (mx, my, mz) = (sx / s, sy / s, sz / s);
    let (cxx, cyy, cxy) = (sxx / s - mx * mx, syy / s - my * my, sxy / s - mx * my);
    let (cxz, cyz) = (sxz / s - mx * mz, syz / s - my * mz);
    let det = cxx * cyy - cxy * cxy;
    if det.abs() < 1e-12 {
        return (mz, 0.0, 0.0);
    }
    let a = (cxz * cyy - cyz * cxy) / det;
    let bb = (cyz * cxx - cxz * cxy) / det;
    (mz - a * mx - bb * my, a, bb)
}

/// Level an AFM height image in place: plane and line-by-line (median)
/// offsets fitted to the background only, particles (the upper Otsu class,
/// dilated) masked out; two passes. The background ends at zero height.
pub fn level(img: &mut GrayImage) {
    let (w, h) = (img.w, img.h);
    let orig = img.data.clone();
    let mut bgmask = vec![true; w * h];
    for _pass in 0..3 {
        let (c, a, b) = plane(&orig, w, &bgmask);
        let mut d: Vec<f32> = orig
            .iter()
            .enumerate()
            .map(|(i, &v)| v - (c + a * (i % w) as f64 + b * (i / w) as f64) as f32)
            .collect();
        for y in 0..h {
            let row = &mut d[y * w..(y + 1) * w];
            let mut bgv: Vec<f32> = (0..w)
                .filter(|&x| bgmask[y * w + x])
                .map(|x| row[x])
                .collect();
            // Rows that are mostly particle keep the plane only.
            if bgv.len() >= w / 5 {
                let m = median(&mut bgv);
                row.iter_mut().for_each(|v| *v -= m);
            }
        }
        let mut all: Vec<f32> = (0..w * h).filter(|&i| bgmask[i]).map(|i| d[i]).collect();
        let m = median(&mut all);
        d.iter_mut().for_each(|v| *v -= m);
        img.data = d;
        // New mask: above the Otsu threshold, dilated by 2 px.
        let t = crate::segment::otsu(&img.data);
        let fg: Vec<bool> = img.data.iter().map(|&v| v > t).collect();
        let mut next = vec![true; w * h];
        for (i, &f) in fg.iter().enumerate() {
            if f {
                let (x, y) = (i % w, i / w);
                for yy in y.saturating_sub(2)..(y + 3).min(h) {
                    for xx in x.saturating_sub(2)..(x + 3).min(w) {
                        next[yy * w + xx] = false;
                    }
                }
            }
        }
        if next.iter().filter(|&&v| v).count() < w * h / 10 {
            break;
        }
        bgmask = next;
    }
}

/// Detection threshold for AFM heights: median + 4 robust standard
/// deviations (MAD) of the image, i.e. of the substrate when particles
/// cover less than half of it.
pub fn substrate_threshold(d: &[f32]) -> f32 {
    let mut v = d.to_vec();
    let m = median(&mut v);
    let mut dev: Vec<f32> = d.iter().map(|x| (x - m).abs()).collect();
    let mad = median(&mut dev);
    m + 4.0 * 1.4826 * mad
}

/// Height of each particle (nm): its maximum minus the median of a ring of
/// background around it (pixels within `ring` px of the particle that are
/// not foreground).
pub fn particle_heights(
    z: &GrayImage,
    fg: &[bool],
    pix: &[Option<Vec<usize>>],
    ring: usize,
) -> Vec<f64> {
    let (w, h) = (z.w, z.h);
    pix.iter()
        .map(|p| {
            let Some(p) = p else { return f64::NAN };
            if p.is_empty() {
                return f64::NAN;
            }
            let top = p
                .iter()
                .map(|&i| z.data[i])
                .fold(f32::NEG_INFINITY, f32::max);
            let (mut x0, mut x1, mut y0, mut y1) = (usize::MAX, 0, usize::MAX, 0);
            for &i in p {
                let (x, y) = (i % w, i / w);
                (x0, x1, y0, y1) = (x0.min(x), x1.max(x), y0.min(y), y1.max(y));
            }
            let (x0, y0) = (x0.saturating_sub(ring), y0.saturating_sub(ring));
            let (x1, y1) = ((x1 + ring).min(w - 1), (y1 + ring).min(h - 1));
            let mut bg: Vec<f32> = (y0..=y1)
                .flat_map(|y| (x0..=x1).map(move |x| y * w + x))
                .filter(|&i| !fg[i])
                .map(|i| z.data[i])
                .collect();
            let base = if bg.len() >= 8 { median(&mut bg) } else { 0.0 };
            (top - base) as f64
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Height map with spherical caps of radius r and height hgt on a
    /// tilted plane with line offsets.
    pub(crate) fn synthetic(w: usize, h: usize, r: f64, hgt: f64) -> Vec<f32> {
        let mut z = vec![0f32; w * h];
        for y in 0..h {
            let off = ((y * 7919) % 13) as f32 * 0.3;
            for x in 0..w {
                let mut v = 0.02 * x as f32 + 0.01 * y as f32 + off;
                for cy in (30..h - 20).step_by(60) {
                    for cx in (30..w - 20).step_by(60) {
                        let d2 = (x as f64 - cx as f64).powi(2) + (y as f64 - cy as f64).powi(2);
                        if d2 < r * r {
                            v += (hgt * (1.0 - d2 / (r * r)).sqrt()) as f32;
                        }
                    }
                }
                z[y * w + x] = v;
            }
        }
        z
    }

    fn gwy_bytes(w: usize, h: usize, z_m: &[f64], xreal_m: f64) -> Vec<u8> {
        fn obj(name: &str, body: Vec<u8>) -> Vec<u8> {
            let mut o = name.as_bytes().to_vec();
            o.push(0);
            o.extend((body.len() as u32).to_le_bytes());
            o.extend(body);
            o
        }
        fn key(k: &str, t: u8) -> Vec<u8> {
            let mut o = k.as_bytes().to_vec();
            o.push(0);
            o.push(t);
            o
        }
        let unit = |u: &str| {
            let mut b = key("unitstr", b's');
            b.extend(u.as_bytes());
            b.push(0);
            obj("GwySIUnit", b)
        };
        let mut f = Vec::new();
        f.extend(key("xres", b'i'));
        f.extend((w as i32).to_le_bytes());
        f.extend(key("yres", b'i'));
        f.extend((h as i32).to_le_bytes());
        f.extend(key("xreal", b'd'));
        f.extend(xreal_m.to_le_bytes());
        f.extend(key("yreal", b'd'));
        f.extend((xreal_m * h as f64 / w as f64).to_le_bytes());
        f.extend(key("si_unit_xy", b'o'));
        f.extend(unit("m"));
        f.extend(key("si_unit_z", b'o'));
        f.extend(unit("m"));
        f.extend(key("data", b'D'));
        f.extend((z_m.len() as u32).to_le_bytes());
        z_m.iter().for_each(|v| f.extend(v.to_le_bytes()));
        let mut c = Vec::new();
        c.extend(key("/0/data/title", b's'));
        c.extend(b"Height\0");
        c.extend(key("/0/data", b'o'));
        c.extend(obj("GwyDataField", f));
        let mut out = b"GWYP".to_vec();
        out.extend(obj("GwyContainer", c));
        out
    }

    #[test]
    fn gwy_level_and_heights() {
        let (w, h) = (300, 240);
        let z = synthetic(w, h, 15.0, 8.0);
        let zm: Vec<f64> = z.iter().map(|&v| v as f64 * 1e-9).collect();
        let b = gwy_bytes(w, h, &zm, 3e-6);
        let mut li = decode_afm(&b, Path::new("t.gwy")).unwrap();
        assert!((li.metadata_pixel_size_nm.unwrap() - 10.0).abs() < 1e-9);
        assert!(li.afm_height);
        level(&mut li.image);
        // Background flat near zero; caps about 8 nm high.
        let bgs: Vec<f32> = (0..w).map(|x| li.image.data[5 * w + x]).collect();
        assert!(bgs.iter().all(|v| v.abs() < 0.3), "{:?}", &bgs[..10]);
        let top = li.image.data[30 * w + 30];
        assert!((top - 8.0).abs() < 0.3, "top {top}");
    }

    #[test]
    fn nanoscope_header_and_data() {
        let (w, h) = (64usize, 64usize);
        let hdr = format!(
            "\\*File list\r\n\\Version: 0x05120000\r\n\\*Scanner list\r\n\\@Sens. Zsens: V 20.0 nm/V\r\n\\*Ciao scan list\r\n\\Scan Size: 640 640 nm\r\n\\*Ciao image list\r\n\\Data offset: 4096\r\n\\Data length: {}\r\n\\Bytes/pixel: 2\r\n\\Samps/line: {w}\r\n\\Number of lines: {h}\r\n\\@2:Image Data: S [Height] \"Height\"\r\n\\@2:Z scale: V [Sens. Zsens] (0.006713867 V/LSB) 440.0000 V\r\n\\*File list end\r\n",
            w * h * 2
        );
        let mut b = hdr.into_bytes();
        b.resize(4096, 0);
        for i in 0..w * h {
            let y = i / w; // stored bottom line first
            b.extend(((y as i16) * 100).to_le_bytes());
        }
        let li = decode_afm(&b, Path::new("t.001")).unwrap();
        assert!((li.metadata_pixel_size_nm.unwrap() - 10.0).abs() < 1e-9);
        // bottom stored line (y=0) is the last row; top row = stored line 63.
        let per = 440.0 / 65536.0 * 20.0;
        let top = li.image.data[0] as f64;
        assert!((top - 6300.0 * per).abs() < 1e-3, "{top}");
        assert_eq!(li.image.data[(h - 1) * w], 0.0);
    }

    #[test]
    fn ibw_height_layer() {
        let (nx, ny, nl) = (32usize, 24usize, 2usize);
        let mut b = vec![0u8; 64 + 320];
        b[0..2].copy_from_slice(&5i16.to_le_bytes());
        let npnts = nx * ny * nl;
        let wfm = 320 + npnts * 4;
        b[4..8].copy_from_slice(&(wfm as i32).to_le_bytes());
        // dim labels for dimension 2: 3 x 32 bytes
        b[36 + 8..36 + 12].copy_from_slice(&(96i32).to_le_bytes());
        let wh = 64;
        b[wh + 12..wh + 16].copy_from_slice(&(npnts as i32).to_le_bytes());
        b[wh + 16..wh + 18].copy_from_slice(&2i16.to_le_bytes());
        for (k, n) in [nx, ny, nl, 0].iter().enumerate() {
            b[wh + 68 + 4 * k..wh + 72 + 4 * k].copy_from_slice(&(*n as i32).to_le_bytes());
        }
        b[wh + 84..wh + 92].copy_from_slice(&(5e-9f64).to_le_bytes());
        b[wh + 148] = b'm';
        b[wh + 152] = b'm';
        for l in 0..nl {
            for i in 0..nx * ny {
                let v = if l == 0 {
                    99.0f32
                } else {
                    (i / nx) as f32 * 1e-9
                };
                b.extend(v.to_le_bytes());
            }
        }
        let mut lab = vec![0u8; 96];
        lab[32..32 + 9].copy_from_slice(b"Amplitude");
        lab[64..64 + 13].copy_from_slice(b"HeightRetrace");
        b.extend(lab);
        let li = decode_afm(&b, Path::new("t.ibw")).unwrap();
        assert!((li.metadata_pixel_size_nm.unwrap() - 5.0).abs() < 1e-9);
        assert!(li.notes[0].contains("HeightRetrace"));
        assert!((li.image.data[0] - (ny - 1) as f32).abs() < 1e-4);
    }
}
