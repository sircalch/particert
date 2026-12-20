//! Per-image processing: loading, segmentation, local edge sweep and the
//! per-particle measurements every budget term is computed from.

use crate::image_io::{load_tiff, LoadedImage};
use crate::local::local_sweep;
use crate::local::ROSE_K;
use crate::measure::{pixel_lists, Particle};
use crate::params::{Params, Polarity};
use crate::segment::{detection_mask, gaussian_blur, label, levels, otsu};
use rayon::prelude::*;
use std::path::{Path, PathBuf};

/// One particle measured at every edge fraction (None where the contour
/// could not be closed).
pub(crate) type Sweep = Vec<Option<Particle>>;

pub(crate) const SWEEP_STEPS: usize = 7;
pub(crate) const NOMINAL: usize = SWEEP_STEPS / 2;

pub(crate) struct ImageResult {
    pub(crate) loaded: LoadedImage,
    pub(crate) pixel_size_nm: f64,
    pub(crate) scale_source: String,
    /// |user - metadata| / metadata, when both exist.
    pub(crate) scale_discrepancy: Option<f64>,
    pub(crate) bright: bool,
    pub(crate) otsu: f32,
    pub(crate) level_bg: f32,
    pub(crate) level_fg: f32,
    /// Detected objects whose local contour could not be closed.
    pub(crate) n_leaked: usize,
    /// Own-segmentation objects rejected by the Rose criterion.
    pub(crate) n_undetectable: usize,
    /// Own-segmentation objects rejected as background texture, and the
    /// (contrast threshold, d') of the split when one was found.
    pub(crate) n_texture: usize,
    /// Objects dropped because they touch a zone the user chose to ignore.
    pub(crate) n_ignored: usize,
    /// Objects the user removed by hand.
    pub(crate) n_removed: usize,
    /// Panel gutters found (composite figure): the image is not certified.
    pub(crate) composite: usize,
    /// Smoothing actually used (auto_sigma may raise it).
    pub(crate) sigma_used: f32,
    /// Contrast / noise of the image at the requested smoothing.
    pub(crate) snr0: f64,
    /// The user's analysis region for this image, if any.
    pub(crate) region: Option<serde_json::Value>,
    pub(crate) texture_split: Option<(f64, f64)>,
    /// Per detected particle, one measurement per edge fraction.
    pub(crate) comps: Vec<Vec<Option<Particle>>>,
    /// Per particle: (effective blur sigma px, diameter correction px).
    pub(crate) blur: Vec<Option<(f64, f64)>>,
    /// Nominal contour pixels (only kept when masks are saved).
    pub(crate) nominal_pix: Vec<Option<Vec<usize>>>,
    pub(crate) segmentation: String,
    /// Raw nominal ECDs (nm) with the alternative neck ratios.
    pub(crate) alt_split: Vec<Vec<f64>>,
    /// Detection mask (50 % global threshold) of the own segmentation.
    pub(crate) detect: Vec<bool>,
    /// Fraction of detected foreground lying in agglomerates (components
    /// holding two or more segments).
    pub(crate) f_contact: f64,
    /// Fibre mode: the fibres measured (no particles then).
    pub(crate) fibres: Option<crate::fibre::FibreImage>,
}

/// Find and load a mask/label image for `image` in `dir`. Accepted names:
/// <stem>.tif, <stem>_m.tif, <stem>_mask.tif, <stem>_labels.tif (.tiff too).
/// Binary masks are labelled with 4-connectivity (touching particles must be
/// separated by a background line); images with more than two values are
/// taken as label images.
pub(crate) fn load_external_labels(
    dir: &Path,
    image: &Path,
    w: usize,
    h: usize,
    crop: Option<(usize, usize, usize)>,
) -> Result<(Vec<u32>, usize, String), String> {
    let stem = image
        .file_stem()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_default();
    let cand = ["", "_m", "_mask", "_labels"]
        .iter()
        .flat_map(|suf| ["tif", "tiff"].map(|e| dir.join(format!("{stem}{suf}.{e}"))))
        .find(|q| q.is_file() && q != image)
        .ok_or_else(|| format!("no mask for {stem} in {}", dir.display()))?;
    let mut m = load_tiff(&cand, 0, false)?;
    // A mask of the whole image when only a region is analysed (crop =
    // offset x0, y0 and the full image width): cut the same region.
    if let Some((x0, y0, full_w)) = crop {
        if m.image.w == full_w && m.image.w != w && m.image.h >= y0 + h && full_w >= x0 + w {
            let mut data = Vec::with_capacity(w * h);
            for y in y0..y0 + h {
                data.extend_from_slice(&m.image.data[y * full_w + x0..y * full_w + x0 + w]);
            }
            m.image = crate::image_io::GrayImage { w, h, data };
        }
    }
    if m.image.w != w || m.image.h < h {
        return Err(format!(
            "{}: mask size {}x{} does not match image {}x{}",
            cand.display(),
            m.image.w,
            m.image.h,
            w,
            h
        ));
    }
    let data = &m.image.data[..w * h];
    let mut vals: Vec<u32> = data.iter().map(|&v| v.max(0.0).round() as u32).collect();
    let mut uniq = vals.clone();
    uniq.sort_unstable();
    uniq.dedup();
    let name = cand
        .file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_default();
    if uniq.len() <= 2 {
        let b: Vec<bool> = vals.iter().map(|&v| v > 0).collect();
        let (l, n) = crate::segment::label_conn(&b, w, h, false);
        return Ok((l, n, format!("{name} (binary, 4-connected)")));
    }
    let map: std::collections::HashMap<u32, u32> = uniq
        .iter()
        .filter(|&&v| v > 0)
        .enumerate()
        .map(|(i, &v)| (v, i as u32 + 1))
        .collect();
    vals.iter_mut()
        .for_each(|v| *v = if *v == 0 { 0 } else { map[v] });
    Ok((vals, map.len(), format!("{name} (label image)")))
}

impl ImageResult {
    /// Nominal (50 % local edge) measurements with the blur-curvature
    /// correction applied.
    pub(crate) fn nominal(&self) -> impl Iterator<Item = Particle> + '_ {
        self.comps.iter().zip(&self.blur).filter_map(|(c, b)| {
            c[NOMINAL].as_ref().map(|q| {
                let d = b.map(|x| x.1).unwrap_or(0.0);
                let mut q = q.clone();
                q.ecd_px += d;
                q.feret_max_px += d;
                q.feret_min_px += d;
                q
            })
        })
    }
}

/// Inverse standard normal CDF (Acklam's rational approximation).
pub(crate) fn probit(p: f64) -> f64 {
    let a = [
        -3.969683028665376e+01,
        2.209460984245205e+02,
        -2.759285104469687e+02,
        1.383_577_518_672_69e+02,
        -3.066479806614716e+01,
        2.506628277459239e+00,
    ];
    let b = [
        -5.447609879822406e+01,
        1.615858368580409e+02,
        -1.556989798598866e+02,
        6.680131188771972e+01,
        -1.328068155288572e+01,
    ];
    let c = [
        -7.784894002430293e-03,
        -3.223964580411365e-01,
        -2.400758277161838e+00,
        -2.549732539343734e+00,
        4.374664141464968e+00,
        2.938163982698783e+00,
    ];
    let d = [
        7.784695709041462e-03,
        3.224671290700398e-01,
        2.445134137142996e+00,
        3.754408661907416e+00,
    ];
    let pl = 0.02425;
    if p < pl {
        let q = (-2.0 * p.ln()).sqrt();
        (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5])
            / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0)
    } else if p <= 1.0 - pl {
        let q = p - 0.5;
        let r = q * q;
        (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q
            / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0)
    } else {
        -probit(1.0 - p)
    }
}

/// Effective blur from the edge sweep and the curvature correction.
///
/// For a Gaussian-blurred edge the contour at fraction f sits at
/// sigma * probit(f) from the true edge, so the radius change across the
/// sweep gives sigma. A blurred convex contour of radius R is pulled inwards
/// by about sigma^2 / (2R) at the 50 % level; the diameter correction is
/// therefore sigma^2 / R. Applied only where R >= 3 sigma (asymptotic regime).
pub(crate) fn blur_correction(
    c: &[Option<Particle>],
    z_span: f64,
    enabled: bool,
) -> Option<(f64, f64)> {
    let (lo, nom, hi) = (
        c.first()?.as_ref()?,
        c[NOMINAL].as_ref()?,
        c.last()?.as_ref()?,
    );
    let sigma = (lo.ecd_px - hi.ecd_px) / 2.0 / z_span;
    if !(sigma > 0.0) {
        return None;
    }
    let r = nom.ecd_px / 2.0;
    let delta = if enabled && r >= 3.0 * sigma {
        sigma * sigma / r
    } else {
        0.0
    };
    Some((sigma, delta))
}

pub fn collect_paths(inputs: &[PathBuf]) -> Result<Vec<PathBuf>, String> {
    let mut out = Vec::new();
    for p in inputs {
        if p.is_dir() {
            let mut v: Vec<PathBuf> = std::fs::read_dir(p)
                .map_err(|e| format!("{}: {e}", p.display()))?
                .filter_map(|e| e.ok().map(|e| e.path()))
                .filter(|q| crate::image_io::is_image(q))
                .collect();
            v.sort();
            out.extend(v);
        } else if p.is_file() {
            out.push(p.clone());
        } else {
            return Err(format!("{}: not found", p.display()));
        }
    }
    if out.is_empty() {
        return Err("no TIFF images found".into());
    }
    Ok(out)
}

pub(crate) fn edge_fractions(level: f64, range: f64) -> Vec<f64> {
    (0..SWEEP_STEPS)
        .map(|i| level - range + 2.0 * range * i as f64 / (SWEEP_STEPS - 1) as f64)
        .collect()
}

/// Automatic smoothing: raised when contrast/noise after the default
/// smoothing is below AUTO_SIGMA_BELOW, until it reaches AUTO_SIGMA_TARGET.
/// Real SEM, BAM, BBBC039 and expert-set images measure >= 16.
const AUTO_SIGMA_BELOW: f64 = 6.0;
const AUTO_SIGMA_TARGET: f64 = 8.0;

/// Median equivalent radius (px) of the objects of a first segmentation
/// (smoothed by 2 px, so that noise specks do not count as objects), with
/// the polarity the analysis would choose.
fn typical_radius_px(raw: &crate::image_io::GrayImage, p: &Params, force: Option<bool>) -> f32 {
    let img = gaussian_blur(raw, 2.0);
    let t = otsu(&img.data);
    let (bg, fg, mut bright) = levels(&img.data, t, force);
    if force.is_none()
        && crate::segment::chosen_side_is_network(
            &img.data,
            img.w,
            img.h,
            bg + 0.5 * (fg - bg),
            bright,
        )
    {
        bright = !bright;
    }
    let (bg, fg, _) = levels(&img.data, t, Some(bright));
    let m = crate::segment::mask(&img.data, bg + 0.5 * (fg - bg), bright);
    let (lab, n) = crate::segment::label(&m, img.w, img.h);
    let mut size = vec![0usize; n + 1];
    for &l in &lab {
        size[l as usize] += 1;
    }
    let mut a: Vec<usize> = size[1..]
        .iter()
        .copied()
        .filter(|&s| s >= p.min_area_px.max(20))
        .collect();
    if a.is_empty() {
        return 0.0;
    }
    let k = a.len() / 2;
    let med = *a.select_nth_unstable(k).1;
    (med as f32 / std::f32::consts::PI).sqrt()
}

pub(crate) fn process_image(path: &Path, p: &Params) -> Result<ImageResult, String> {
    let mut loaded = load_tiff(path, p.crop_bottom, true)?;
    // Colour marks (frame, arrows) on a grey micrograph: filled at full
    // size; the zone is cut to the analysis region below.
    let full_w = loaded.image.w;
    let colour = loaded
        .colour_marks
        .take()
        .and_then(|m| crate::annotations::mask_colour(&mut loaded.image, &m));
    // AFM height data (native file) or an AFM picture the user marked.
    let afm = loaded.afm_height || p.afm;
    let mut ignored: Option<Vec<bool>> = None;
    let mut region = None;
    let mut own_px = None;
    let mut edits_region: Option<crate::regions::Region> = None;
    // Offset and full width of the analysis region, for external masks.
    let mut ext_crop: Option<(usize, usize, usize)> = None;
    let user = match &p.regions_file {
        Some(f) => crate::regions::load(f)?.remove(&loaded.file_name),
        None => None,
    };
    // Zone check: the whole image, with the user's ignored zones and
    // corrections but without the crop.
    let user = user.map(|mut r| {
        if p.full_image {
            r.crop = None;
        }
        r
    });
    // Uniform margins around the micrograph (a figure cut from a page):
    // analysed as if the user had cropped them.
    let mut eff = user.clone();
    let mut auto_margins = false;
    if p.masks_dir.is_none() && !loaded.afm_height && eff.as_ref().is_none_or(|r| r.crop.is_none())
    {
        if let Some(c) = crate::regions::auto_margins(&loaded.image) {
            let mut r = eff.unwrap_or_default();
            r.crop = Some(c);
            eff = Some(r);
            auto_margins = true;
        }
    }
    if let Some(r) = &eff {
        {
            if let Some([x0, y0, _, _]) = r.crop {
                ext_crop = Some((x0, y0, loaded.image.w));
            }
            let (m, note) = crate::regions::apply(&mut loaded.image, r)
                .map_err(|e| format!("{}: {e}", loaded.file_name))?;
            let note = if auto_margins {
                note.replacen(
                    "analysis region",
                    "uniform figure margins trimmed: analysis region",
                    1,
                )
            } else {
                note
            };
            if !note.is_empty() {
                loaded.notes.push(note);
            }
            ignored = m;
            own_px = r.pixel_size_nm;
            if r.has_edits() {
                edits_region = Some(r.clone());
            }
            let mut j = r.to_json();
            if auto_margins {
                j["auto_margins"] = serde_json::json!(true);
            }
            region = Some(j);
        }
    }
    if let Some((zone, note)) = colour {
        let (ox, oy) = eff
            .as_ref()
            .and_then(|r| r.crop)
            .map_or((0, 0), |c| (c[0], c[1]));
        let (w, h) = (loaded.image.w, loaded.image.h);
        let cut: Vec<bool> = (0..h)
            .flat_map(|y| (0..w).map(move |x| (y + oy) * full_w + x + ox))
            .map(|i| zone.get(i).copied().unwrap_or(false))
            .collect();
        if cut.iter().any(|&b| b) {
            ignored = Some(match ignored.take() {
                Some(a) => a.iter().zip(&cut).map(|(a, b)| *a || *b).collect(),
                None => cut,
            });
            loaded.notes.push(note);
        }
    }
    let mut composite = 0;
    if !loaded.afm_height && p.masks_dir.is_none() {
        composite = crate::annotations::composite_gutters(&loaded.image);
        if composite > 0 {
            loaded.notes.push(format!(
                "composite figure: {composite} white or black gutter(s) run across the image, so it holds several panels that may have different scales; split it into panels (app: Split panels; or crop each panel) before measuring"
            ));
        }
        if let Some((zone, lines)) = crate::text::find_text(&mut loaded.image) {
            ignored = Some(match ignored.take() {
                Some(m) => m.iter().zip(&zone).map(|(a, b)| *a || *b).collect(),
                None => zone,
            });
            loaded.notes.push(format!(
                "text in the image ignored: {lines} line(s) of letters or numbers (data bar, labels); objects touching them are left out"
            ));
        }
        if let Some((zone, note)) = crate::annotations::find_insets(&loaded.image) {
            ignored = Some(match ignored.take() {
                Some(m) => m.iter().zip(&zone).map(|(a, b)| *a || *b).collect(),
                None => zone,
            });
            loaded.notes.push(note);
        }
    }
    if !loaded.afm_height {
        if let Some(note) = crate::annotations::mask_annotations(&mut loaded.image) {
            loaded.notes.push(note);
        }
    }
    if afm {
        crate::afm::level(&mut loaded.image);
        loaded.notes.push(
            "AFM levelling: sample tilt (plane) and scan-line offsets removed, fitted to the background with the particles masked out".to_string(),
        );
    }
    // Small particles on a textured support film: flatten the support.
    let support = p.support && p.masks_dir.is_none() && !afm;
    let mut support_bright = None;
    if support {
        let given = match p.polarity {
            Polarity::Auto => None,
            Polarity::Bright => Some(true),
            Polarity::Dark => Some(false),
        };
        support_bright = Some(crate::support::flatten(&mut loaded.image, given));
        loaded.notes.push(
            "support film: slowly varying background (support thickness, shading) subtracted, fitted with the particles masked out".to_string(),
        );
    }
    let (pixel_size_nm, scale_source, scale_discrepancy) =
        match (own_px.or(p.pixel_size_nm), loaded.metadata_pixel_size_nm) {
            (Some(u), Some(m)) => (
                u,
                format!(
                    "user value (metadata: {m:.6} nm, {})",
                    loaded.metadata_source.clone().unwrap_or_default()
                ),
                Some((u - m).abs() / m),
            ),
            (Some(u), None) => (u, "user value (no metadata found)".to_string(), None),
            (None, Some(m)) => (m, loaded.metadata_source.clone().unwrap_or_default(), None),
            (None, None) => {
                return Err(format!(
                    "{}: no pixel size in metadata; pass the pixel size in nm",
                    path.display()
                ))
            }
        };
    if !(pixel_size_nm > 0.0) {
        return Err(format!("{}: pixel size must be positive", path.display()));
    }
    let scale_source = if own_px.is_some() {
        scale_source.replacen("user value", "user value for this image (regions file)", 1)
    } else {
        scale_source
    };
    if p.fibres {
        let force = match p.polarity {
            Polarity::Auto => None,
            Polarity::Bright => Some(true),
            Polarity::Dark => Some(false),
        };
        let fr = edge_fractions(p.edge_level, p.edge_range);
        let fracs = [p.edge_level, fr[0], fr[fr.len() - 1]];
        let f = crate::fibre::measure(&loaded.image, ignored.as_deref(), p.sigma, force, &fracs);
        return Ok(ImageResult {
            pixel_size_nm,
            scale_source,
            scale_discrepancy,
            bright: f.bright,
            otsu: f.otsu,
            level_bg: f.level_bg,
            level_fg: f.level_fg,
            n_leaked: 0,
            n_undetectable: 0,
            n_texture: 0,
            n_ignored: 0,
            n_removed: 0,
            composite,
            sigma_used: p.sigma,
            snr0: f64::NAN,
            region,
            texture_split: None,
            comps: Vec::new(),
            blur: Vec::new(),
            nominal_pix: Vec::new(),
            segmentation:
                "fibre centrelines (Otsu threshold, Zhang-Suen thinning) and cross profiles"
                    .to_string(),
            alt_split: Vec::new(),
            detect: Vec::new(),
            f_contact: 0.0,
            fibres: Some(f),
            loaded,
        });
    }
    let mut sigma_used = p.sigma;
    #[allow(unused_mut)]
    let mut img = crate::prof::time("main: blur", || gaussian_blur(&loaded.image, p.sigma));
    let snr_req = crate::segment::class_snr(&img.data);
    if p.auto_sigma && p.masks_dir.is_none() {
        // Noisy for its contrast (grainy support film, JPEG): contours of
        // single particles come out jagged and look like aggregates. Smooth
        // more: up to 4 px, 1/150 of the short side and a quarter of the
        // typical particle radius (so small particles keep their shape).
        let snr0 = snr_req;
        if snr0 < AUTO_SIGMA_BELOW {
            let force = match p.polarity {
                Polarity::Auto => support_bright.or(afm.then_some(true)),
                Polarity::Bright => Some(true),
                Polarity::Dark => Some(false),
            };
            let r = typical_radius_px(&loaded.image, p, force);
            let cap = (loaded.image.w.min(loaded.image.h) as f32 / 150.0)
                .min(4.0)
                .min(r / 4.0);
            for s in [2.0f32, 3.0, 4.0] {
                if s > cap || s <= sigma_used {
                    break;
                }
                img = gaussian_blur(&loaded.image, s);
                sigma_used = s;
                if crate::segment::class_snr(&img.data) >= AUTO_SIGMA_TARGET {
                    break;
                }
            }
            if sigma_used > p.sigma {
                loaded.notes.push(format!(
                    "noisy image (contrast/noise {snr0:.1} after the default smoothing): smoothing raised to {sigma_used} px"
                ));
            }
        }
    }
    let mut t0 = otsu(&img.data);
    // AFM: particles stand clearly above the substrate's roughness (ripples,
    // terraces, grains). Threshold at least 4 robust SDs above the substrate.
    if afm && p.masks_dir.is_none() {
        let ta = crate::afm::substrate_threshold(&img.data);
        if ta > t0 {
            t0 = ta;
            loaded.notes.push(
                "AFM: detection threshold raised above the substrate roughness (median + 4 robust SD)".to_string(),
            );
        }
    }
    // Support film: particles stand beyond the support's own noise.
    if let Some(b) = support_bright {
        t0 = crate::support::threshold(&img.data, b, p.support_k);
        loaded.notes.push(format!(
            "support film: detection threshold beyond the support's noise (median {} {} robust SD); particles taken as {}",
            if b { "+" } else { "-" },
            p.support_k,
            if b { "bright" } else { "dark" }
        ));
    }
    // AFM: particles stand above the substrate (high = bright).
    let force = match p.polarity {
        Polarity::Auto => support_bright.or(afm.then_some(true)),
        Polarity::Bright => Some(true),
        Polarity::Dark => Some(false),
    };
    let fracs = edge_fractions(p.edge_level, p.edge_range);
    let ext = match &p.masks_dir {
        Some(d) => Some(load_external_labels(d, path, img.w, img.h, ext_crop)?),
        None => None,
    };
    let clip = ext.as_ref().map(|_| 3usize);
    // Set when the threshold had to be re-estimated without extreme objects.
    let mut outlier_retry = false;
    let (bg, fg, bright, lab, n, segmentation) = if let Some((lab, n, src)) = ext {
        // Polarity and levels from the given particles vs the rest.
        let (mut inside, mut outside) = (Vec::new(), Vec::new());
        for (v, &l) in img.data.iter().zip(&lab) {
            if l > 0 {
                inside.push(*v)
            } else {
                outside.push(*v)
            }
        }
        let med = |mut v: Vec<f32>| {
            if v.is_empty() {
                return f32::NAN;
            }
            let m = v.len() / 2;
            *v.select_nth_unstable_by(m, |a, b| a.partial_cmp(b).unwrap())
                .1
        };
        let (fi, bo) = (med(inside), med(outside));
        let bright = match force {
            Some(b) => b,
            None => fi > bo,
        };
        let seg = match &p.masks_source {
            Some(tool) => format!("external labels ({tool}): {src}"),
            None => format!("external labels: {src}"),
        };
        (bo, fi, bright, lab, n, seg)
    } else {
        let (mut bg, mut fg, mut bright) = levels(&img.data, t0, force);
        if force.is_none()
            && crate::segment::chosen_side_is_network(
                &img.data,
                img.w,
                img.h,
                bg + 0.5 * (fg - bg),
                bright,
            )
        {
            (bg, fg, bright) = levels(&img.data, t0, Some(!bright));
            loaded.notes.push(format!(
                "polarity: particles taken as {} — the other phase forms one connected network between densely packed particles",
                if bright { "bright" } else { "dark" }
            ));
        }
        let detect = detection_mask(&img.data, img.w, img.h, bg + 0.5 * (fg - bg), bright);
        let (mut lab, mut n) = crate::prof::time("main: labels+split", || {
            own_labels(&detect, img.w, img.h, p)
        });
        // A few extreme objects (a saturated cluster, a charging spot) can
        // pull Otsu's threshold above every ordinary particle, leaving
        // almost nothing to measure. Only then: threshold again within the
        // other class, and keep that if it finds more objects.
        let count = |lab: &[u32], n: usize| {
            pixel_lists(lab, n)
                .iter()
                .skip(1)
                .filter(|q| q.len() >= p.min_area_px.max(1))
                .count()
        };
        let n_found = count(&lab, n);
        if n_found < OUTLIER_RETRY_BELOW {
            let rest: Vec<f32> = img
                .data
                .iter()
                .copied()
                .filter(|&v| if bright { v <= t0 } else { v > t0 })
                .collect();
            if rest.len() > img.data.len() / 2 {
                let (bg2, fg2, _) = levels(&img.data, otsu(&rest), Some(bright));
                let d2 = detection_mask(&img.data, img.w, img.h, bg2 + 0.5 * (fg2 - bg2), bright);
                let (lab2, n2) = own_labels(&d2, img.w, img.h, p);
                let n2_found = count(&lab2, n2);
                if n2_found > n_found {
                    loaded.notes.push(format!(
                        "threshold re-estimated without the most extreme intensities: {n_found} object(s) at the first threshold, {n2_found} at the second"
                    ));
                    (bg, fg, lab, n) = (bg2, fg2, lab2, n2);
                    outlier_retry = true;
                }
            }
        }
        let s = if p.split_touching {
            "PartiCert (local threshold + watershed)"
        } else {
            "PartiCert (local threshold)"
        };
        (bg, fg, bright, lab, n, s.to_string())
    };
    // Manual corrections (remove / cut / join) on the labels.
    let (mut lab, mut n) = (lab, n);
    let mut removed: Option<Vec<bool>> = None;
    let mut n_removed = 0;
    if let Some(r) = &edits_region {
        let (n2, e) = crate::regions::edit_labels(r, &mut lab, n, &mut img, fg);
        n = n2;
        n_removed = e.n_removed;
        loaded.notes.push(format!(
            "manual corrections: {} object(s) added, {} removed, {} cut(s) made, {} join(s) made",
            e.n_added,
            e.n_removed,
            r.cut.len(),
            e.n_joined
        ));
        removed = Some(e.removed);
    }
    let pix = pixel_lists(&lab, n);
    let min_area = p.min_area_px.max(1);
    // Objects touching an ignored zone are dropped before measurement.
    let dropped = ignored
        .as_ref()
        .map(|m| crate::regions::touching(m, &pix, img.w, img.h));
    let is_dropped =
        |l: usize| dropped.as_ref().is_some_and(|d| d[l]) || removed.as_ref().is_some_and(|r| r[l]);
    let n_ignored = (1..=n)
        .filter(|&l| pix[l].len() >= min_area && dropped.as_ref().is_some_and(|d| d[l]))
        .count();
    let detect = detection_mask(&img.data, img.w, img.h, bg + 0.5 * (fg - bg), bright);
    let (rel, f_contact) = if clip.is_none() {
        rel_sizes(&detect, &pix, img.w, img.h, min_area)
    } else {
        (vec![f64::INFINITY; n + 1], 0.0)
    };
    let keep_pix = p.save_masks || loaded.afm_height || (p.selection_test && clip.is_none());
    #[allow(clippy::type_complexity)]
    let swept: Vec<Option<(Sweep, Option<Vec<usize>>, f64)>> = (1..=n)
        .into_par_iter()
        .filter(|&l| pix[l].len() >= min_area && !is_dropped(l))
        .map(|l| {
            let r = crate::prof::time("main: local_sweep", || {
                local_sweep(&img, &lab, l as u32, &pix[l], bright, &fracs, bg, clip)
            });
            // Own segmentation: objects that fail the Rose criterion cannot
            // be told apart from background noise or texture.
            if clip.is_none() && r.rose < ROSE_K {
                return None;
            }
            let contrast = (r.peak - r.bg).abs() as f64;
            let c: Vec<Option<Particle>> = r
                .per_fraction
                .into_iter()
                .map(|q| {
                    q.filter(|q| q.area_px >= min_area).map(|mut q| {
                        q.rel_size = rel[l];
                        q.contrast = contrast;
                        q
                    })
                })
                .collect();
            Some((c, if keep_pix { r.nominal_pixels } else { None }, contrast))
        })
        .collect();
    let n_undetectable = swept.iter().filter(|s| s.is_none()).count();
    let swept: Vec<(Sweep, Option<Vec<usize>>, f64)> = swept.into_iter().flatten().collect();
    // Background texture: split the contrasts of all detected objects into
    // two populations if they clearly form two (see texture.rs). The contrast
    // does not depend on the edge level, and every object enters, so the
    // split is the same at any edge level and for aggregates and isolated
    // particles alike (a split estimated on a small subset, e.g. the few
    // isolated objects of a crowded field, would not represent the rest).
    // After an outlier retry the ordinary particles would form the "faint"
    // group next to the extreme objects: no texture split on such images.
    if outlier_retry && clip.is_none() && p.texture_filter {
        loaded.notes.push(
            "background-texture filter skipped: the extreme objects that set the first threshold would make the ordinary particles look like texture"
                .to_string(),
        );
    }
    let texture_split = if clip.is_none() && p.texture_filter && !outlier_retry {
        let contrasts: Vec<f64> = swept.iter().map(|s| s.2).collect();
        crate::texture::texture_split(&contrasts)
    } else {
        None
    };
    // Native AFM heights: every object already stands above the substrate's
    // calibrated roughness. A split that keeps only a handful of the tallest
    // objects describes a tail of the size distribution, not texture: it is
    // not applied when fewer than 30 objects would remain.
    let texture_split = match texture_split {
        Some((cut, _)) if loaded.afm_height => {
            let kept = swept.iter().filter(|s| s.2 >= cut).count();
            if kept < crate::analysis::MIN_CERTIFIED_PARTICLES {
                loaded.notes.push(format!(
                    "AFM height data: background-texture split not applied (it would keep only {kept} of {} objects that all stand above the substrate roughness)",
                    swept.len()
                ));
                None
            } else {
                texture_split
            }
        }
        t => t,
    };
    let before = swept.len();
    let (comps, nominal_pix): (Vec<Sweep>, Vec<Option<Vec<usize>>>) = swept
        .into_iter()
        .filter(|s| texture_split.is_none_or(|(cut, _)| s.2 >= cut))
        .map(|(c, px, _)| (c, px))
        .unzip();
    let n_texture = before - comps.len();
    // Heights on calibrated AFM data: maximum above the local background.
    let mut comps = comps;
    if loaded.afm_height {
        let fg: Vec<bool> = lab.iter().map(|&l| l > 0).collect();
        let hs = crate::afm::particle_heights(&loaded.image, &fg, &nominal_pix, 4);
        for (c, hgt) in comps.iter_mut().zip(hs) {
            if let Some(q) = c[NOMINAL].as_mut() {
                q.height_nm = hgt;
            }
        }
    }
    let n_leaked = comps.iter().filter(|c| c[NOMINAL].is_none()).count();

    // Splitting sensitivity: re-segment with a stricter and a looser neck
    // criterion and keep the raw nominal-edge ECDs (nm) of the included
    // particles. The same object filters as the nominal analysis apply (Rose
    // criterion and the background-texture cut), so that only the cut
    // criterion differs between the three segmentations.
    let alt_split: Vec<Vec<f64>> = if p.split_touching && clip.is_none() && p.neck_range > 0.0 {
        let detect = detection_mask(&img.data, img.w, img.h, bg + 0.5 * (fg - bg), bright);
        [p.neck_ratio - p.neck_range, p.neck_ratio + p.neck_range]
            .iter()
            .map(|&nr| {
                let nr = nr.clamp(0.3, 0.99);
                let (mut lab2, mut n2) = crate::split::split(&detect, img.w, img.h, nr, 2.0);
                // The same manual corrections (the image is already painted).
                let removed2 = edits_region.as_ref().map(|r| {
                    let mut scratch = img.clone();
                    let (m, e) = crate::regions::edit_labels(r, &mut lab2, n2, &mut scratch, fg);
                    n2 = m;
                    e.removed
                });
                let pix2 = pixel_lists(&lab2, n2);
                let rel2 = rel_sizes(&detect, &pix2, img.w, img.h, min_area).0;
                let drop2 = ignored
                    .as_ref()
                    .map(|m| crate::regions::touching(m, &pix2, img.w, img.h));
                (1..=n2)
                    .into_par_iter()
                    .filter(|&l| {
                        pix2[l].len() >= min_area
                            && !drop2.as_ref().is_some_and(|d| d[l])
                            && !removed2.as_ref().is_some_and(|d| d[l])
                    })
                    .filter_map(|l| {
                        let r = local_sweep(
                            &img,
                            &lab2,
                            l as u32,
                            &pix2[l],
                            bright,
                            &[p.edge_level],
                            bg,
                            None,
                        );
                        let contrast = (r.peak - r.bg).abs() as f64;
                        if r.rose < ROSE_K || texture_split.is_some_and(|(cut, _)| contrast < cut) {
                            return None;
                        }
                        r.per_fraction
                            .into_iter()
                            .next_back()
                            .flatten()
                            .map(|mut q| {
                                q.rel_size = rel2[l];
                                q
                            })
                    })
                    .filter(|q| q.area_px >= min_area && included(q, p))
                    .map(|q| q.ecd_px * pixel_size_nm)
                    .collect()
            })
            .collect()
    } else if clip.is_some() && !p.masks_alt.is_empty() {
        // External segmentation at other settings of the same tool: the
        // same measurement (local edge, clip) on each alternative labelling.
        let mut out = Vec::new();
        for d in &p.masks_alt {
            let (lab2, n2, _) = load_external_labels(d, path, img.w, img.h, ext_crop)?;
            let pix2 = pixel_lists(&lab2, n2);
            let drop2 = ignored
                .as_ref()
                .map(|m| crate::regions::touching(m, &pix2, img.w, img.h));
            out.push(
                (1..=n2)
                    .into_par_iter()
                    .filter(|&l| pix2[l].len() >= min_area && !drop2.as_ref().is_some_and(|d| d[l]))
                    .filter_map(|l| {
                        local_sweep(
                            &img,
                            &lab2,
                            l as u32,
                            &pix2[l],
                            bright,
                            &[p.edge_level],
                            bg,
                            clip,
                        )
                        .per_fraction
                        .into_iter()
                        .next_back()
                        .flatten()
                    })
                    .filter(|q| q.area_px >= min_area && included(q, p))
                    .map(|q| q.ecd_px * pixel_size_nm)
                    .collect(),
            );
        }
        out
    } else {
        Vec::new()
    };
    let z_span = probit(p.edge_level + p.edge_range) - probit(p.edge_level - p.edge_range);
    let blur = comps
        .iter()
        .map(|c| blur_correction(c, z_span, p.blur_correction))
        .collect();
    Ok(ImageResult {
        loaded,
        pixel_size_nm,
        scale_source,
        scale_discrepancy,
        bright,
        otsu: t0,
        level_bg: bg,
        level_fg: fg,
        n_leaked,
        n_undetectable,
        n_texture,
        n_ignored,
        n_removed,
        composite,
        sigma_used,
        snr0: snr_req,
        region,
        texture_split,
        comps,
        blur,
        nominal_pix,
        segmentation,
        alt_split,
        detect,
        f_contact,
        fibres: None,
    })
}

/// Own segmentation labels (watershed split or plain components).
/// Fewer measurable objects than this at the global threshold trigger one
/// retry within the other Otsu class (see the own-segmentation branch).
const OUTLIER_RETRY_BELOW: usize = 5;

pub(crate) fn own_labels(detect: &[bool], w: usize, h: usize, p: &Params) -> (Vec<u32>, usize) {
    if p.split_touching {
        crate::split::split(detect, w, h, p.neck_ratio, 2.0)
    } else {
        label(detect, w, h)
    }
}

/// Nominal (local edge at `edge_level`, no blur correction) particles of an in-memory
/// image with the own segmentation and a fixed polarity. Used by the
/// spike-in selection test.
///
/// `near`: only objects whose local-contour window (bounding box plus the
/// margin `local_sweep` uses), widened by `tol`, holds one of these points
/// are measured. The contour, and so the centroid, of every other object
/// lies farther than `tol` from all of them, so restricting the work to the
/// objects near the spikes leaves the recovery outcomes unchanged.
pub(crate) fn nominal_particles(
    raw: &crate::image_io::GrayImage,
    p: &Params,
    bright: bool,
    near: Option<(&[(f64, f64)], f64)>,
) -> Vec<Particle> {
    use crate::prof::time;
    let img = time("spike: blur", || gaussian_blur(raw, p.sigma));
    let t0 = time("spike: otsu", || otsu(&img.data));
    let (bg, fg, bright) = time("spike: levels", || levels(&img.data, t0, Some(bright)));
    let detect = time("spike: detection_mask", || {
        detection_mask(&img.data, img.w, img.h, bg + 0.5 * (fg - bg), bright)
    });
    let (lab, n) = time("spike: labels+split", || {
        own_labels(&detect, img.w, img.h, p)
    });
    let pix = pixel_lists(&lab, n);
    let min_area = p.min_area_px.max(1);
    let rel = time("spike: rel_sizes", || {
        rel_sizes(&detect, &pix, img.w, img.h, min_area).0
    });
    let w = img.w;
    let is_near = |px: &[usize]| {
        let Some((pts, tol)) = near else { return true };
        let (mut x0, mut y0, mut x1, mut y1) = (usize::MAX, usize::MAX, 0, 0);
        for &i in px {
            let (x, y) = (i % w, i / w);
            x0 = x0.min(x);
            y0 = y0.min(y);
            x1 = x1.max(x);
            y1 = y1.max(y);
        }
        // Same margin as local_sweep, plus one pixel of slack.
        let m = ((px.len() as f64 / std::f64::consts::PI).sqrt().ceil()).max(4.0) + 3.0 + tol;
        pts.iter().any(|&(sx, sy)| {
            sx >= x0 as f64 - m && sx <= x1 as f64 + m && sy >= y0 as f64 - m && sy <= y1 as f64 + m
        })
    };
    (1..=n)
        .into_par_iter()
        .filter(|&l| pix[l].len() >= min_area && is_near(&pix[l]))
        .filter_map(|l| {
            let r = crate::prof::time("spike: local_sweep", || {
                local_sweep(
                    &img,
                    &lab,
                    l as u32,
                    &pix[l],
                    bright,
                    &[p.edge_level],
                    bg,
                    None,
                )
            });
            (r.rose >= ROSE_K)
                .then_some(r)?
                .per_fraction
                .pop()
                .flatten()
                .map(|mut q| {
                    q.rel_size = rel[l];
                    q
                })
        })
        .filter(|q| q.area_px >= min_area)
        .collect()
}

pub(crate) fn included(q: &Particle, p: &Params) -> bool {
    isolated(q, p.aggregate_solidity, p.fragment_ratio)
}

/// Not cut by the border, not an aggregate (solidity) and not a fragment.
pub(crate) fn isolated(q: &Particle, solidity_cut: f64, fragment_ratio: f64) -> bool {
    !q.touches_edge && q.solidity >= solidity_cut && q.rel_size >= fragment_ratio
}

/// For each segment label: its area over the area of the largest other segment
/// lying in the same connected component of the detection mask. Also returns
/// the fraction of foreground (in segments >= min_area) that lies in
/// components holding two or more such segments.
pub(crate) fn rel_sizes(
    detect: &[bool],
    pix: &[Vec<usize>],
    w: usize,
    h: usize,
    min_area: usize,
) -> (Vec<f64>, f64) {
    let (comp, nc) = label(detect, w, h);
    let n = pix.len().saturating_sub(1);
    let parent: Vec<u32> = (0..=n)
        .map(|l| {
            if l == 0 || pix[l].is_empty() {
                0
            } else {
                comp[pix[l][pix[l].len() / 2]]
            }
        })
        .collect();
    let (mut best, mut second) = (vec![0usize; nc + 1], vec![0usize; nc + 1]);
    for l in 1..=n {
        let (c, a) = (parent[l] as usize, pix[l].len());
        if c == 0 {
            continue;
        }
        if a > best[c] {
            second[c] = best[c];
            best[c] = a;
        } else if a > second[c] {
            second[c] = a;
        }
    }
    let mut big = vec![0usize; nc + 1];
    let mut area = vec![0usize; nc + 1];
    for l in 1..=n {
        let c = parent[l] as usize;
        if c == 0 || pix[l].len() < min_area {
            continue;
        }
        big[c] += 1;
        area[c] += pix[l].len();
    }
    let tot: usize = area.iter().sum();
    let multi: usize = (1..=nc).filter(|&c| big[c] >= 2).map(|c| area[c]).sum();
    let f_contact = if tot > 0 {
        multi as f64 / tot as f64
    } else {
        0.0
    };
    let rel = (0..=n)
        .map(|l| {
            let c = parent[l] as usize;
            if l == 0 || c == 0 {
                return f64::INFINITY;
            }
            let a = pix[l].len();
            let other = if a == best[c] { second[c] } else { best[c] };
            if other == 0 {
                f64::INFINITY
            } else {
                a as f64 / other as f64
            }
        })
        .collect();
    (rel, f_contact)
}
