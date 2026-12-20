//! Image loading with pixel-size metadata: TIFF (FEI/Thermo, Zeiss, ImageJ)
//! and Gatan DigitalMicrograph .dm3/.dm4; common formats (PNG, JPEG, BMP,
//! GIF, WebP) are read without metadata.

use sha2::{Digest, Sha256};
use std::io::Cursor;
use std::path::Path;
use tiff::decoder::{Decoder, DecodingResult};
use tiff::tags::Tag;

#[derive(Clone)]
pub struct GrayImage {
    pub w: usize,
    pub h: usize,
    pub data: Vec<f32>,
}

pub struct LoadedImage {
    pub file_name: String,
    pub sha256: String,
    pub image: GrayImage,
    /// Pixel size found in the file metadata, in nm.
    pub metadata_pixel_size_nm: Option<f64>,
    pub metadata_source: Option<String>,
    pub notes: Vec<String>,
    /// Data are calibrated AFM heights in nm (native AFM file).
    pub afm_height: bool,
    /// Strongly coloured pixels of a grey micrograph (frames, arrows, boxes
    /// drawn in colour), same size as `image`.
    pub colour_marks: Option<Vec<bool>>,
}

/// A pixel is a colour mark when its channels differ by more than this
/// fraction of the full scale (grey micrographs: 0; JPEG chroma noise: a few
/// percent).
const COLOUR_CHROMA: f32 = 0.25;
/// Colour marks are annotations only if they cover less than this fraction
/// of the image (otherwise the image is a colour picture).
const COLOUR_MAX_FRACTION: f64 = 0.2;

/// Strongly coloured pixels of an RGB image that is otherwise grey.
fn colour_marks(raw: &[f32], ch: usize, n: usize) -> Option<Vec<bool>> {
    let full = if raw.iter().any(|&v| v > 255.0) {
        65535.0
    } else {
        255.0
    };
    let m: Vec<bool> = (0..n)
        .map(|i| {
            let p = &raw[i * ch..i * ch + 3];
            let (lo, hi) = (p[0].min(p[1]).min(p[2]), p[0].max(p[1]).max(p[2]));
            hi - lo > COLOUR_CHROMA * full
        })
        .collect();
    let c = m.iter().filter(|&&b| b).count();
    (c > 0 && (c as f64) < COLOUR_MAX_FRACTION * n as f64).then_some(m)
}

const TAG_FEI: u16 = 34682;
const TAG_ZEISS: u16 = 34118;

/// Minimal reader for the first IFD of a classic TIFF: returns
/// (field type, count, raw value bytes) for a tag. Used for vendor text
/// tags with non-ASCII bytes and for palette images.
fn raw_tag(b: &[u8], code: u16) -> Option<(u16, usize, Vec<u8>)> {
    let le = match b.get(0..2)? {
        b"II" => true,
        b"MM" => false,
        _ => return None,
    };
    let u16_at = |o: usize| -> Option<u16> {
        let s: [u8; 2] = b.get(o..o + 2)?.try_into().ok()?;
        Some(if le {
            u16::from_le_bytes(s)
        } else {
            u16::from_be_bytes(s)
        })
    };
    let u32_at = |o: usize| -> Option<u32> {
        let s: [u8; 4] = b.get(o..o + 4)?.try_into().ok()?;
        Some(if le {
            u32::from_le_bytes(s)
        } else {
            u32::from_be_bytes(s)
        })
    };
    if u16_at(2)? != 42 {
        return None; // BigTIFF not handled here
    }
    let ifd = u32_at(4)? as usize;
    let n = u16_at(ifd)? as usize;
    for k in 0..n {
        let e = ifd + 2 + 12 * k;
        if u16_at(e)? != code {
            continue;
        }
        let typ = u16_at(e + 2)?;
        let count = u32_at(e + 4)? as usize;
        let size: usize = match typ {
            1 | 2 | 6 | 7 => 1,
            3 | 8 => 2,
            4 | 9 | 11 => 4,
            5 | 10 | 12 => 8,
            _ => return None,
        };
        let len = size.checked_mul(count)?;
        let data = if len <= 4 {
            b.get(e + 8..e + 8 + len)?.to_vec()
        } else {
            let off = u32_at(e + 8)? as usize;
            b.get(off..off.checked_add(len)?)?.to_vec()
        };
        // Normalise multi-byte values to little-endian for the callers.
        let data = if le || size == 1 {
            data
        } else {
            data.chunks(size)
                .flat_map(|c| c.iter().rev().copied())
                .collect()
        };
        return Some((typ, count, data));
    }
    None
}

fn raw_tag_text(b: &[u8], code: u16) -> Option<String> {
    let (_, _, d) = raw_tag(b, code)?;
    // Latin-1 decoding: vendor tags often contain bytes such as 0xB5 (µ).
    Some(
        d.iter()
            .map(|&c| if c == 0 { '\n' } else { c as char })
            .collect(),
    )
}

fn raw_tag_uints(b: &[u8], code: u16) -> Option<Vec<u64>> {
    let (typ, _, d) = raw_tag(b, code)?;
    Some(match typ {
        1 => d.iter().map(|&x| x as u64).collect(),
        3 => d
            .chunks(2)
            .map(|c| u16::from_le_bytes([c[0], c[1]]) as u64)
            .collect(),
        4 => d
            .chunks(4)
            .map(|c| u32::from_le_bytes([c[0], c[1], c[2], c[3]]) as u64)
            .collect(),
        _ => return None,
    })
}

/// Uncompressed 8-bit palette images (e.g. Zeiss SmartSEM), mapped through
/// the colour map to luminance.
fn decode_palette(b: &[u8], w: usize, h: usize) -> Option<Vec<f32>> {
    let comp = raw_tag_uints(b, 259).map(|v| v[0]).unwrap_or(1);
    let bits = raw_tag_uints(b, 258).map(|v| v[0]).unwrap_or(1);
    if comp != 1 || bits != 8 {
        return None;
    }
    let offs = raw_tag_uints(b, 273)?;
    let cnts = raw_tag_uints(b, 279)?;
    let cmap = raw_tag_uints(b, 320)?;
    if cmap.len() != 3 * 256 || offs.len() != cnts.len() {
        return None;
    }
    let mut idx = Vec::with_capacity(w * h);
    for (o, c) in offs.iter().zip(&cnts) {
        idx.extend_from_slice(b.get(*o as usize..o.checked_add(*c)? as usize)?);
    }
    if idx.len() < w * h {
        return None;
    }
    Some(
        idx[..w * h]
            .iter()
            .map(|&i| {
                let i = i as usize;
                (0.299 * cmap[i] as f32
                    + 0.587 * cmap[256 + i] as f32
                    + 0.114 * cmap[512 + i] as f32)
                    / 257.0
            })
            .collect(),
    )
}

fn tag_text<R: std::io::Read + std::io::Seek>(
    dec: &mut Decoder<R>,
    bytes: &[u8],
    tag: Tag,
) -> Option<String> {
    let code = tag.to_u16();
    raw_tag_text(bytes, code)
        .or_else(|| dec.get_tag_ascii_string(tag).ok())
        .or_else(|| {
            dec.get_tag_u8_vec(tag)
                .ok()
                .map(|v| String::from_utf8_lossy(&v).into_owned())
        })
}

/// Convert "value unit" to nm.
fn to_nm(value: f64, unit: &str) -> Option<f64> {
    let u = unit.trim().to_lowercase();
    let f = match u.as_str() {
        "pm" => 1e-3,
        "nm" => 1.0,
        "um" | "µm" | "μm" | "micron" | "microns" | "\\u00b5m" => 1e3,
        "mm" => 1e6,
        "m" => 1e9,
        _ => return None,
    };
    Some(value * f)
}

/// FEI/Thermo: [Scan] PixelWidth (m) and [Image] ResolutionY (rows without databar).
pub fn parse_fei(text: &str) -> (Option<f64>, Option<usize>) {
    let mut section = String::new();
    let mut px = None;
    let mut resy = None;
    for line in text.lines() {
        let l = line.trim();
        if l.starts_with('[') {
            section = l.to_string();
            continue;
        }
        if let Some((k, v)) = l.split_once('=') {
            let (k, v) = (k.trim(), v.trim());
            if section == "[Scan]" && k == "PixelWidth" {
                px = v.parse::<f64>().ok().filter(|x| *x > 0.0).map(|m| m * 1e9);
            }
            if section == "[Image]" && k == "ResolutionY" {
                resy = v.parse::<usize>().ok();
            }
        }
    }
    (px, resy)
}

/// Zeiss SmartSEM: "Image Pixel Size = 2.345 nm".
pub fn parse_zeiss(text: &str) -> Option<f64> {
    for line in text.lines() {
        if line.trim_start().starts_with("Image Pixel Size") {
            let (_, v) = line.split_once('=')?;
            let mut it = v.split_whitespace();
            let val: f64 = it.next()?.parse().ok()?;
            let unit = it.next().unwrap_or("nm");
            return to_nm(val, unit);
        }
    }
    None
}

/// ImageJ: ImageDescription "unit=nm" + XResolution (pixels per unit).
pub fn parse_imagej(desc: &str, xres: f64) -> Option<f64> {
    if !desc.contains("ImageJ") || xres <= 0.0 {
        return None;
    }
    let unit = desc
        .lines()
        .find_map(|l| l.trim().strip_prefix("unit="))?
        .trim();
    to_nm(1.0 / xres, unit)
}

/// Gatan DigitalMicrograph file, by extension.
pub fn is_dm(path: &Path) -> bool {
    path.extension()
        .map(|e| matches!(e.to_string_lossy().to_lowercase().as_str(), "dm3" | "dm4"))
        .unwrap_or(false)
}

/// File extensions the loader accepts (lower case).
pub const IMAGE_EXTENSIONS: &[&str] = &[
    "tif", "tiff", "dm3", "dm4", "png", "jpg", "jpeg", "bmp", "gif", "webp", "gwy", "ibw", "spm",
];

/// A file the loader can read, by extension (Nanoscope files with a
/// numbered extension such as .001 by their first bytes).
pub fn is_image(path: &Path) -> bool {
    let Some(e) = path.extension().map(|e| e.to_string_lossy().to_lowercase()) else {
        return false;
    };
    if IMAGE_EXTENSIONS.contains(&e.as_str()) {
        return true;
    }
    if !e.is_empty() && e.chars().all(|c| c.is_ascii_digit()) {
        use std::io::Read;
        let mut head = [0u8; 12];
        return std::fs::File::open(path)
            .and_then(|mut f| f.read_exact(&mut head))
            .is_ok()
            && crate::afm::is_afm(path, &head);
    }
    false
}

/// PNG, JPEG, BMP, GIF or WebP, by extension.
fn is_common(path: &Path) -> bool {
    path.extension()
        .map(|e| {
            matches!(
                e.to_string_lossy().to_lowercase().as_str(),
                "png" | "jpg" | "jpeg" | "bmp" | "gif" | "webp"
            )
        })
        .unwrap_or(false)
}

/// Load a TIFF, a .dm3/.dm4 file (see [`crate::dm`]) or a PNG, JPEG, BMP,
/// GIF or WebP image.
pub fn load_tiff(
    path: &Path,
    crop_bottom: usize,
    detect_databar: bool,
) -> Result<LoadedImage, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    if crate::afm::is_afm(path, &bytes[..bytes.len().min(16)]) {
        return crate::afm::decode_afm(&bytes, path);
    }
    if is_dm(path) {
        return crate::dm::decode_dm(&bytes, path, crop_bottom);
    }
    if is_common(path) {
        return decode_common(&bytes, path, crop_bottom, detect_databar);
    }
    decode_tiff(&bytes, path, crop_bottom, detect_databar)
}

/// Decode PNG, JPEG, BMP, GIF or WebP bytes. These formats carry no pixel
/// size, so it must be given. Colour is mapped to luminance with the same
/// weights as for TIFF; 16-bit PNG keeps its 16 bits.
pub fn decode_common(
    bytes: &[u8],
    path: &Path,
    crop_bottom: usize,
    detect_databar: bool,
) -> Result<LoadedImage, String> {
    use image::{ColorType, DynamicImage};
    let sha256 = format!("{:x}", Sha256::digest(bytes));
    let img = image::load_from_memory(bytes).map_err(|e| format!("{}: {e}", path.display()))?;
    let (w, h) = (img.width() as usize, img.height() as usize);
    let mut notes = Vec::new();
    let wide = matches!(
        img.color(),
        ColorType::L16 | ColorType::La16 | ColorType::Rgb16 | ColorType::Rgba16
    );
    let (raw, ch): (Vec<f32>, usize) = match (&img, img.color().has_color(), wide) {
        (_, false, false) => (
            img.to_luma8()
                .into_raw()
                .into_iter()
                .map(f32::from)
                .collect(),
            1,
        ),
        (_, false, true) => (
            img.to_luma16()
                .into_raw()
                .into_iter()
                .map(f32::from)
                .collect(),
            1,
        ),
        (DynamicImage::ImageRgb16(_) | DynamicImage::ImageRgba16(_), true, _) => (
            img.to_rgb16()
                .into_raw()
                .into_iter()
                .map(f32::from)
                .collect(),
            3,
        ),
        _ => (
            img.to_rgb8()
                .into_raw()
                .into_iter()
                .map(f32::from)
                .collect(),
            3,
        ),
    };
    // Grey images saved as RGB (common for JPEG exports): keep one channel.
    let (raw, ch) = if ch == 3
        && (0..raw.len() / 3).all(|i| raw[3 * i] == raw[3 * i + 1] && raw[3 * i] == raw[3 * i + 2])
    {
        (raw.into_iter().step_by(3).collect(), 1)
    } else {
        (raw, ch)
    };
    let ext = path
        .extension()
        .map(|e| e.to_string_lossy().to_lowercase())
        .unwrap_or_default();
    if ext == "jpg" || ext == "jpeg" {
        notes.push(
            "JPEG is lossy: compression artefacts can move particle edges; use TIFF where the microscope can save it".to_string(),
        );
    }
    finish(
        raw,
        ch,
        w,
        h,
        h,
        None,
        None,
        notes,
        sha256,
        path,
        crop_bottom,
        detect_databar,
    )
}

/// Decode TIFF bytes; `path` only names the image in messages and results.
/// Never panics on malformed input (see the fuzz test).
pub fn decode_tiff(
    bytes: &[u8],
    path: &Path,
    crop_bottom: usize,
    detect_databar: bool,
) -> Result<LoadedImage, String> {
    let sha256 = format!("{:x}", Sha256::digest(bytes));
    let err = |e: tiff::TiffError| format!("{}: {e}", path.display());
    let mut dec = Decoder::new(Cursor::new(bytes)).map_err(err)?;
    let (w, h) = dec.dimensions().map_err(err)?;
    let (w, h) = (w as usize, h as usize);
    let mut notes = Vec::new();

    let mut meta_px = None;
    let mut meta_src = None;
    let mut rows = h;
    if let Some(t) = tag_text(&mut dec, bytes, Tag::Unknown(TAG_FEI)) {
        let (px, resy) = parse_fei(&t);
        if px.is_some() {
            meta_px = px;
            meta_src = Some("FEI/Thermo metadata ([Scan] PixelWidth)".to_string());
        }
        if let Some(ry) = resy {
            if ry > 0 && ry < h {
                rows = ry;
                notes.push(format!(
                    "databar removed: kept {ry} of {h} rows (FEI ResolutionY)"
                ));
            }
        }
    }
    if meta_px.is_none() {
        if let Some(t) = tag_text(&mut dec, bytes, Tag::Unknown(TAG_ZEISS)) {
            if let Some(px) = parse_zeiss(&t) {
                meta_px = Some(px);
                meta_src = Some("Zeiss metadata (Image Pixel Size)".to_string());
            }
        }
    }
    if meta_px.is_none() {
        // XResolution is a RATIONAL: read it as [numerator, denominator].
        let xres = dec
            .get_tag_u32_vec(Tag::XResolution)
            .ok()
            .filter(|v| v.len() == 2 && v[1] != 0)
            .map(|v| v[0] as f64 / v[1] as f64);
        if let (Some(desc), Some(xres)) = (tag_text(&mut dec, bytes, Tag::ImageDescription), xres) {
            if let Some(px) = parse_imagej(&desc, xres) {
                meta_px = Some(px);
                meta_src = Some("ImageJ calibration (unit + XResolution)".to_string());
            }
        }
    }

    let raw: Vec<f32> = match dec.read_image() {
        Err(e) => {
            let palette = raw_tag_uints(bytes, 262).map(|v| v[0]) == Some(3);
            match palette.then(|| decode_palette(bytes, w, h)).flatten() {
                Some(v) => {
                    notes.push("palette TIFF mapped to luminance".to_string());
                    v
                }
                None => return Err(err(e)),
            }
        }
        Ok(r) => match r {
            DecodingResult::U8(v) => v.into_iter().map(|x| x as f32).collect(),
            DecodingResult::U16(v) => v.into_iter().map(|x| x as f32).collect(),
            DecodingResult::U32(v) => v.into_iter().map(|x| x as f32).collect(),
            DecodingResult::I8(v) => v.into_iter().map(|x| x as f32).collect(),
            DecodingResult::I16(v) => v.into_iter().map(|x| x as f32).collect(),
            DecodingResult::F32(v) => v,
            DecodingResult::F64(v) => v.into_iter().map(|x| x as f32).collect(),
            _ => return Err(format!("{}: unsupported sample format", path.display())),
        },
    };
    let n = w * h;
    if n == 0 || !raw.len().is_multiple_of(n) {
        return Err(format!("{}: unexpected pixel buffer size", path.display()));
    }
    let ch = raw.len() / n;
    finish(
        raw,
        ch,
        w,
        h,
        rows,
        meta_px,
        meta_src,
        notes,
        sha256,
        path,
        crop_bottom,
        detect_databar,
    )
}

/// Shared tail of the decoders: luminance, finiteness check, databar,
/// cropping. `rows` is the image height without a databar known from
/// metadata.
#[allow(clippy::too_many_arguments)]
fn finish(
    raw: Vec<f32>,
    ch: usize,
    w: usize,
    h: usize,
    mut rows: usize,
    meta_px: Option<f64>,
    meta_src: Option<String>,
    mut notes: Vec<String>,
    sha256: String,
    path: &Path,
    crop_bottom: usize,
    detect_databar: bool,
) -> Result<LoadedImage, String> {
    let n = w * h;
    if n == 0 || raw.len() != n * ch {
        return Err(format!("{}: unexpected pixel buffer size", path.display()));
    }
    let mut marks = None;
    let gray: Vec<f32> = if ch == 1 {
        raw
    } else if let Some((g, name)) = (ch >= 3).then(|| colormap_order(&raw, ch, n)).flatten() {
        notes.push(format!(
            "false-colour image (the '{name}' colour map, as used for AFM heights) converted to its colour-scale position"
        ));
        g
    } else if ch >= 3 {
        notes.push("color image converted to luminance".to_string());
        marks = colour_marks(&raw, ch, n);
        (0..n)
            .map(|i| 0.299 * raw[i * ch] + 0.587 * raw[i * ch + 1] + 0.114 * raw[i * ch + 2])
            .collect()
    } else {
        (0..n).map(|i| raw[i * ch]).collect()
    };

    let bad = gray.iter().filter(|v| !v.is_finite()).count();
    if bad > 0 {
        return Err(format!(
            "{}: {bad} pixel(s) are NaN or infinite; replace them before the analysis",
            path.display()
        ));
    }

    // Burned-in databar (e.g. Zeiss): a block of rows at the bottom that are
    // mostly at the image's minimum value. Detected only when the metadata
    // did not already give the scanned height.
    if detect_databar && rows == h && crop_bottom == 0 {
        let mn = gray.iter().copied().fold(f32::INFINITY, f32::min);
        let mx = gray.iter().copied().fold(f32::NEG_INFINITY, f32::max);
        // Dark bars (most instruments): rows mostly within 2 grey levels of
        // the minimum. White bars (Zeiss exports, figures from papers): the
        // same at the maximum, used only if the bottom rows are not dark.
        let at = |y: usize, v0: f32| {
            let r = &gray[y * w..(y + 1) * w];
            let tol = if v0 == mn {
                2.0
            } else {
                2.0f32.max(0.01 * (mx - mn))
            };
            r.iter().filter(|&&v| (v - v0).abs() <= tol).count() as f64 >= 0.6 * w as f64
        };
        let v0 = if (h.saturating_sub(4)..h).all(|y| !at(y, mx))
            || (h.saturating_sub(4)..h).any(|y| at(y, mn))
        {
            mn
        } else {
            mx
        };
        let dark_row = |y: usize| at(y, v0);
        // Allow a few non-dark rows below the bar (some instruments add them).
        let skip = (0..h).rev().take(4).take_while(|&y| !dark_row(y)).count();
        // Rows of text inside the bar are dark only in part: a run of up to
        // 24 such rows (at least 30 % dark) is kept if dark rows lie above it.
        let part_dark = |y: usize| {
            let r = &gray[y * w..(y + 1) * w];
            let tol = if v0 == mn {
                2.0
            } else {
                2.0f32.max(0.01 * (mx - mn))
            };
            r.iter().filter(|&&v| (v - v0).abs() <= tol).count() as f64 >= 0.3 * w as f64
        };
        if skip < 4 {
            let mut k = 0;
            let top = h - skip;
            let mut y = top;
            while y > 0 {
                if dark_row(y - 1) {
                    y -= 1;
                    k = top - y;
                    continue;
                }
                let gap = (0..y)
                    .rev()
                    .take(25)
                    .take_while(|&t| part_dark(t) && !dark_row(t))
                    .count();
                if k > 0 && gap <= 24 && y > gap && dark_row(y - gap - 1) {
                    y -= gap;
                    continue;
                }
                break;
            }
            if k >= 8 && k + skip <= h / 4 {
                rows = h - skip - k;
                notes.push(format!(
                    "databar detected and removed: {} rows at the bottom{}",
                    k + skip,
                    if v0 == mn { "" } else { " (white)" }
                ));
            }
        }
    }
    // White information panel with dark text and frame lines (Zeiss and
    // others, and figures from papers): rows almost entirely at the two
    // extremes, mostly white; a few other rows (text, lines) may interrupt.
    if detect_databar && rows == h && crop_bottom == 0 {
        let mn = gray.iter().copied().fold(f32::INFINITY, f32::min);
        let mx = gray.iter().copied().fold(f32::NEG_INFINITY, f32::max);
        let tol = 2.0f32.max(0.02 * (mx - mn));
        let panel_row = |y: usize| {
            let r = &gray[y * w..(y + 1) * w];
            let white = r.iter().filter(|&&v| v >= mx - tol).count();
            let black = r.iter().filter(|&&v| v <= mn + tol).count();
            white as f64 >= 0.3 * w as f64 && (white + black) as f64 >= 0.75 * w as f64
        };
        let (mut top, mut gap) = (h, 0usize);
        for y in (0..h).rev() {
            if panel_row(y) {
                top = y;
                gap = 0;
            } else {
                gap += 1;
                if gap > 3 {
                    break;
                }
            }
        }
        let k = h - top;
        if (12..=h / 4).contains(&k) {
            rows = top;
            notes.push(format!(
                "information panel detected and removed: {k} rows at the bottom (white panel with text)"
            ));
        }
    }
    if crop_bottom > 0 {
        notes.push(format!("{crop_bottom} bottom rows removed by user"));
    }
    let rows = rows.saturating_sub(crop_bottom);
    if rows < 8 {
        return Err(format!(
            "{}: image too small after cropping",
            path.display()
        ));
    }
    let data = gray[..rows * w].to_vec();
    let colour_marks = marks.map(|m| m[..rows * w].to_vec());

    let file_name = path
        .file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_default();
    Ok(LoadedImage {
        file_name,
        sha256,
        image: GrayImage { w, h: rows, data },
        metadata_pixel_size_nm: meta_px,
        metadata_source: meta_src,
        notes,
        afm_height: false,
        colour_marks,
    })
}

/// False-colour maps common for AFM heights. Rainbow maps (jet, turbo)
/// do not follow luminance at all; afmhot and viridis do, but not linearly,
/// which would move the 50 % edge.
#[allow(clippy::excessive_precision)]
fn rainbow_lut(name: &str, t: f32) -> [f32; 3] {
    let c = |v: f32| (v.clamp(0.0, 1.0)) * 255.0;
    match name {
        "jet" => [
            c(1.5 - (4.0 * t - 3.0).abs()),
            c(1.5 - (4.0 * t - 2.0).abs()),
            c(1.5 - (4.0 * t - 1.0).abs()),
        ],
        "afmhot" => [c(2.0 * t), c(2.0 * t - 0.5), c(2.0 * t - 1.0)],
        // Polynomial fit of matplotlib's viridis.
        "viridis" => {
            let p = |k: [f32; 7]| {
                k[0] + t * (k[1] + t * (k[2] + t * (k[3] + t * (k[4] + t * (k[5] + t * k[6])))))
            };
            [
                c(p([
                    0.277727, 0.105093, -0.330862, -4.634230, 6.228270, 4.776385, -5.435456,
                ])),
                c(p([
                    0.005407, 1.404614, 0.214848, -5.799101, 14.179933, -13.745145, 4.645853,
                ])),
                c(p([
                    0.334100, 1.384590, 0.095095, -19.332441, 56.690553, -65.353033, 26.312435,
                ])),
            ]
        }
        // Google's "turbo" polynomial approximation.
        _ => {
            let r = 0.13572138
                + t * (4.6153926
                    + t * (-42.66032258
                        + t * (132.13108234 + t * (-152.94239396 + t * 59.28637943))));
            let g = 0.09140261
                + t * (2.19418839
                    + t * (4.84296658 + t * (-14.18503333 + t * (4.27729857 + t * 2.82956604))));
            let b = 0.1066733
                + t * (12.64194608
                    + t * (-60.58204836
                        + t * (110.36276771 + t * (-89.90310912 + t * 27.34824973))));
            [c(r), c(g), c(b)]
        }
    }
}

/// If the colour pixels lie on a known colour map, return
/// each pixel's position along the map (0..255) and the map's name.
fn colormap_order(raw: &[f32], ch: usize, n: usize) -> Option<(Vec<f32>, &'static str)> {
    let mx = raw.iter().copied().fold(0f32, f32::max);
    let k = if mx > 255.5 { 255.0 / 65535.0 } else { 1.0 };
    for name in ["jet", "turbo", "afmhot", "viridis"] {
        let lut: Vec<[f32; 3]> = (0..256)
            .map(|i| rainbow_lut(name, i as f32 / 255.0))
            .collect();
        // Nearest map position for each colour, cached on a 32^3 grid.
        let mut cache = vec![u16::MAX; 32 * 32 * 32];
        let mut far = 0usize;
        let mut out = Vec::with_capacity(n);
        let mut used = [false; 16];
        for i in 0..n {
            let px = [raw[i * ch] * k, raw[i * ch + 1] * k, raw[i * ch + 2] * k];
            let key = (px[0] as usize / 8) * 1024 + (px[1] as usize / 8) * 32 + px[2] as usize / 8;
            let key = key.min(cache.len() - 1);
            if cache[key] == u16::MAX {
                let q = [
                    (px[0] as usize / 8) as f32 * 8.0 + 4.0,
                    (px[1] as usize / 8) as f32 * 8.0 + 4.0,
                    (px[2] as usize / 8) as f32 * 8.0 + 4.0,
                ];
                let (bi, bd) = lut
                    .iter()
                    .enumerate()
                    .map(|(j, c)| {
                        (
                            j,
                            (c[0] - q[0]).powi(2) + (c[1] - q[1]).powi(2) + (c[2] - q[2]).powi(2),
                        )
                    })
                    .fold((0, f32::INFINITY), |a, b| if b.1 < a.1 { b } else { a });
                cache[key] = if bd <= 40.0 * 40.0 { bi as u16 } else { 300 };
            }
            let j = cache[key];
            if j >= 256 {
                far += 1;
                out.push(0.0);
            } else {
                used[j as usize / 16] = true;
                out.push(j as f32);
            }
        }
        // Nearly all pixels on the map, spread over most of it.
        if far * 50 <= n && used.iter().filter(|&&u| u).count() >= 10 {
            return Some((out, name));
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn jet_colour_map_is_ordered() {
        let n = 256;
        let mut raw = Vec::new();
        for i in 0..n {
            raw.extend(rainbow_lut("jet", i as f32 / 255.0));
        }
        let (g, name) = colormap_order(&raw, 3, n).expect("jet recognised");
        assert_eq!(name, "jet");
        assert!(g.windows(2).filter(|w| w[1] < w[0]).count() == 0);
        // A photo-like colour image is not taken for a colour map.
        let photo: Vec<f32> = (0..3 * 1000).map(|i| ((i * 7919) % 256) as f32).collect();
        assert!(colormap_order(&photo, 3, 1000).is_none());
    }

    #[test]
    fn fei_parsing() {
        let t = "[User]\nDate=x\n[Scan]\nPixelWidth=2.5e-09\n[Image]\nResolutionY=884\n";
        let (px, ry) = parse_fei(t);
        assert!((px.unwrap() - 2.5).abs() < 1e-12);
        assert_eq!(ry, Some(884));
    }

    #[test]
    fn zeiss_parsing() {
        let t = "AP_IMAGE_PIXEL_SIZE\r\nImage Pixel Size = 1.25 µm\r\n";
        assert!((parse_zeiss(t).unwrap() - 1250.0).abs() < 1e-9);
    }

    #[test]
    fn imagej_parsing() {
        let d = "ImageJ=1.54f\nunit=nm\n";
        assert!((parse_imagej(d, 0.5).unwrap() - 2.0).abs() < 1e-12);
    }
}

#[cfg(test)]
mod fuzz {
    use super::*;
    use crate::stats::Rng;

    fn valid_tiff() -> Vec<u8> {
        let mut buf = std::io::Cursor::new(Vec::new());
        let px: Vec<u16> = (0..48 * 40).map(|i| (i * 37 % 4096) as u16).collect();
        let mut enc = tiff::encoder::TiffEncoder::new(&mut buf).unwrap();
        let mut img = enc
            .new_image::<tiff::encoder::colortype::Gray16>(48, 40)
            .unwrap();
        img.encoder()
            .write_tag(Tag::ImageDescription, "ImageJ=1.53\nunit=nm\n")
            .unwrap();
        img.encoder()
            .write_tag(
                Tag::Unknown(TAG_FEI),
                "[Scan]\nPixelWidth=2.5e-09\n[Image]\nResolutionY=36\n",
            )
            .unwrap();
        img.write_data(&px).unwrap();
        buf.into_inner()
    }

    /// Random bit flips, byte overwrites, truncations and insertions of a
    /// valid TIFF must give Ok or Err, never a panic.
    #[test]
    fn malformed_tiffs_never_panic() {
        let base = valid_tiff();
        let ok = decode_tiff(&base, Path::new("base.tif"), 0, true).unwrap();
        assert_eq!(ok.metadata_pixel_size_nm, Some(2.5));
        assert_eq!(ok.image.h, 36);
        let mut rng = Rng::new(7);
        let n = if cfg!(debug_assertions) { 1500 } else { 6000 };
        for case in 0..n {
            let mut b = base.clone();
            for _ in 0..1 + rng.below(8) {
                match rng.below(5) {
                    0 => {
                        let i = rng.below(b.len());
                        b[i] ^= 1 << rng.below(8);
                    }
                    1 => {
                        let i = rng.below(b.len());
                        b[i] = rng.next_u64() as u8;
                    }
                    2 => b.truncate(rng.below(b.len()).max(1)),
                    3 => {
                        // Header and first IFD are the sensitive part.
                        let i = rng.below(b.len().clamp(1, 16));
                        b[i] = [0x00, 0xFF, 0x7F, 0x80][rng.below(4)];
                    }
                    _ => {
                        let i = rng.below(b.len());
                        b.insert(i, rng.next_u64() as u8);
                    }
                }
                if b.is_empty() {
                    break;
                }
            }
            let r = std::panic::catch_unwind(|| decode_tiff(&b, Path::new("f.tif"), 0, true));
            assert!(r.is_ok(), "panic on mutated case {case}");
        }
        // Raw garbage and empty input.
        for len in [0usize, 1, 4, 8, 64, 1000] {
            let b: Vec<u8> = (0..len).map(|_| rng.next_u64() as u8).collect();
            assert!(
                std::panic::catch_unwind(|| decode_tiff(&b, Path::new("g.tif"), 0, true)).is_ok()
            );
        }
    }
}
