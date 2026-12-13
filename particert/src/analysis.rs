//! End-to-end analysis: images -> particles -> uncertainty budget -> certificate.

use crate::image_io::{load_tiff, LoadedImage};
use crate::local::local_sweep;
use crate::measure::{pixel_lists, Particle};
use crate::segment::{gaussian_blur, label, levels, mask, otsu};
use crate::stats::{self, Summary};
use rayon::prelude::*;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

/// One particle measured at every edge fraction (None where the contour
/// could not be closed).
type Sweep = Vec<Option<Particle>>;

/// Version of schema/certificate.schema.json that certificates follow.
pub const CERTIFICATE_SCHEMA_VERSION: &str = "1.0";
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
const SQRT3: f64 = 1.732_050_807_568_877_2;
const SWEEP_STEPS: usize = 7;
const NOMINAL: usize = SWEEP_STEPS / 2;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Polarity {
    Auto,
    Bright,
    Dark,
}

impl Polarity {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.to_lowercase().as_str() {
            "auto" => Ok(Polarity::Auto),
            "bright" => Ok(Polarity::Bright),
            "dark" => Ok(Polarity::Dark),
            _ => Err(format!("polarity must be auto, bright or dark (got {s})")),
        }
    }
}

#[derive(Clone, Debug)]
pub struct Params {
    /// Pixel size in nm given by the user; overrides metadata.
    pub pixel_size_nm: Option<f64>,
    pub polarity: Polarity,
    /// Gaussian smoothing before thresholding, in pixels.
    pub sigma: f32,
    pub min_area_px: usize,
    /// Relative standard uncertainty of the pixel size (magnification calibration).
    pub cal_rel_u: f64,
    /// Edge criterion: threshold placed at 50 % ± `edge_range` between
    /// background and particle levels.
    pub edge_range: f64,
    pub crop_bottom: usize,
    pub bootstrap: usize,
    pub seed: u64,
    /// Target relative sampling uncertainty used for the N recommendation.
    pub target_rel: f64,
    /// Particles with digital solidity below this are treated as aggregates.
    pub aggregate_solidity: f64,
    /// Segments smaller than this fraction of the largest segment in the same
    /// detected component are treated as watershed fragments and excluded.
    pub fragment_ratio: f64,
    pub include_definitional: bool,
    /// Correct the inward shift of blurred convex contours (sigma^2 / R).
    pub blur_correction: bool,
    /// Separate touching particles (distance transform + watershed).
    pub split_touching: bool,
    /// Two particles are separated where the neck is thinner than this
    /// fraction of the smaller particle's inscribed radius.
    pub neck_ratio: f64,
    /// Neck ratios neck_ratio ± neck_range are tried for the splitting term.
    pub neck_range: f64,
    /// Write a label image (particle label per pixel) for every input.
    pub save_masks: bool,
    /// Use particle masks/labels from this folder instead of PartiCert's
    /// own segmentation (e.g. manual, Cellpose, SAM, ImageJ).
    pub masks_dir: Option<PathBuf>,
    /// Spike-in recovery test for size-selective capture by the own
    /// segmentation (skipped with external masks).
    pub selection_test: bool,
    pub spike_rounds: usize,
    pub spikes_per_image: usize,
}

impl Default for Params {
    fn default() -> Self {
        Params {
            pixel_size_nm: None,
            polarity: Polarity::Auto,
            sigma: 1.0,
            min_area_px: 20,
            cal_rel_u: 0.02,
            edge_range: 0.15,
            crop_bottom: 0,
            bootstrap: 2000,
            seed: 42,
            target_rel: 0.01,
            aggregate_solidity: 0.95,
            fragment_ratio: 0.15,
            include_definitional: true,
            blur_correction: true,
            split_touching: true,
            neck_ratio: 0.85,
            neck_range: 0.10,
            save_masks: false,
            masks_dir: None,
            selection_test: true,
            spike_rounds: 4,
            spikes_per_image: 12,
        }
    }
}

/// Largest number of spikes pasted per image and round, and of rounds.
pub const MAX_SPIKES_PER_IMAGE: usize = 200;
pub const MAX_SPIKE_ROUNDS: usize = 100;

impl Params {
    /// Reject parameter values outside the range where the method is defined.
    pub fn validate(&self) -> Result<(), String> {
        let fin = |name: &str,
                   v: f64,
                   lo: f64,
                   hi: f64,
                   lo_open: bool,
                   hi_open: bool|
         -> Result<(), String> {
            let ok_lo = if lo_open { v > lo } else { v >= lo };
            let ok_hi = if hi_open { v < hi } else { v <= hi };
            if v.is_finite() && ok_lo && ok_hi {
                Ok(())
            } else {
                Err(format!(
                    "{name} must be in {}{lo}, {hi}{} (got {v})",
                    if lo_open { "(" } else { "[" },
                    if hi_open { ")" } else { "]" }
                ))
            }
        };
        if let Some(px) = self.pixel_size_nm {
            fin("pixel size (nm)", px, 0.0, f64::MAX, true, false)?;
        }
        fin("sigma", self.sigma as f64, 0.0, 50.0, false, false)?;
        fin("cal_rel_u", self.cal_rel_u, 0.0, 1.0, false, true)?;
        fin("edge_range", self.edge_range, 0.0, 0.45, true, false)?;
        fin("target_rel", self.target_rel, 0.0, 1.0, true, true)?;
        fin(
            "aggregate_solidity",
            self.aggregate_solidity,
            0.0,
            1.0,
            false,
            false,
        )?;
        fin("fragment_ratio", self.fragment_ratio, 0.0, 1.0, false, true)?;
        fin("neck_ratio", self.neck_ratio, 0.0, 1.0, true, true)?;
        fin("neck_range", self.neck_range, 0.0, 1.0, false, true)?;
        if self.spikes_per_image > MAX_SPIKES_PER_IMAGE {
            return Err(format!(
                "spikes_per_image must be at most {MAX_SPIKES_PER_IMAGE} (got {})",
                self.spikes_per_image
            ));
        }
        if self.spike_rounds > MAX_SPIKE_ROUNDS {
            return Err(format!(
                "spike_rounds must be at most {MAX_SPIKE_ROUNDS} (got {})",
                self.spike_rounds
            ));
        }
        Ok(())
    }
}

struct ImageResult {
    loaded: LoadedImage,
    pixel_size_nm: f64,
    scale_source: String,
    /// |user - metadata| / metadata, when both exist.
    scale_discrepancy: Option<f64>,
    bright: bool,
    otsu: f32,
    level_bg: f32,
    level_fg: f32,
    /// Detected objects whose local contour could not be closed.
    n_leaked: usize,
    /// Per detected particle, one measurement per edge fraction.
    comps: Vec<Vec<Option<Particle>>>,
    /// Per particle: (effective blur sigma px, diameter correction px).
    blur: Vec<Option<(f64, f64)>>,
    /// Nominal contour pixels (only kept when masks are saved).
    nominal_pix: Vec<Option<Vec<usize>>>,
    segmentation: String,
    /// Raw nominal ECDs (nm) with the alternative neck ratios.
    alt_split: Vec<Vec<f64>>,
    /// Detection mask (50 % global threshold) of the own segmentation.
    detect: Vec<bool>,
    /// Fraction of detected foreground lying in agglomerates (components
    /// holding two or more segments).
    f_contact: f64,
}

/// Find and load a mask/label image for `image` in `dir`. Accepted names:
/// <stem>.tif, <stem>_m.tif, <stem>_mask.tif, <stem>_labels.tif (.tiff too).
/// Binary masks are labelled with 4-connectivity (touching particles must be
/// separated by a background line); images with more than two values are
/// taken as label images.
fn load_external_labels(
    dir: &Path,
    image: &Path,
    w: usize,
    h: usize,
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
    let m = load_tiff(&cand, 0, false)?;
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
    fn nominal(&self) -> impl Iterator<Item = Particle> + '_ {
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
fn probit(p: f64) -> f64 {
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
fn blur_correction(c: &[Option<Particle>], z_span: f64, enabled: bool) -> Option<(f64, f64)> {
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

pub struct Analysis {
    /// (file stem, width, height, labels) when `save_masks` is set.
    pub label_images: Vec<(String, usize, usize, Vec<u16>)>,
    pub certificate: Value,
    pub particles_csv: String,
    pub summary: String,
}

pub fn collect_paths(inputs: &[PathBuf]) -> Result<Vec<PathBuf>, String> {
    let mut out = Vec::new();
    for p in inputs {
        if p.is_dir() {
            let mut v: Vec<PathBuf> = std::fs::read_dir(p)
                .map_err(|e| format!("{}: {e}", p.display()))?
                .filter_map(|e| e.ok().map(|e| e.path()))
                .filter(|q| {
                    q.extension()
                        .map(|e| {
                            matches!(e.to_string_lossy().to_lowercase().as_str(), "tif" | "tiff")
                        })
                        .unwrap_or(false)
                })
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

fn edge_fractions(range: f64) -> Vec<f64> {
    (0..SWEEP_STEPS)
        .map(|i| 0.5 - range + 2.0 * range * i as f64 / (SWEEP_STEPS - 1) as f64)
        .collect()
}

fn process_image(path: &Path, p: &Params) -> Result<ImageResult, String> {
    let loaded = load_tiff(path, p.crop_bottom, true)?;
    let (pixel_size_nm, scale_source, scale_discrepancy) =
        match (p.pixel_size_nm, loaded.metadata_pixel_size_nm) {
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
    let img = gaussian_blur(&loaded.image, p.sigma);
    let t0 = otsu(&img.data);
    let force = match p.polarity {
        Polarity::Auto => None,
        Polarity::Bright => Some(true),
        Polarity::Dark => Some(false),
    };
    let fracs = edge_fractions(p.edge_range);
    let ext = match &p.masks_dir {
        Some(d) => Some(load_external_labels(d, path, img.w, img.h)?),
        None => None,
    };
    let clip = ext.as_ref().map(|_| 3usize);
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
        (bo, fi, bright, lab, n, format!("external labels: {src}"))
    } else {
        let (bg, fg, bright) = levels(&img.data, t0, force);
        let detect = mask(&img.data, bg + 0.5 * (fg - bg), bright);
        let (lab, n) = own_labels(&detect, img.w, img.h, p);
        let s = if p.split_touching {
            "PartiCert (local threshold + watershed)"
        } else {
            "PartiCert (local threshold)"
        };
        (bg, fg, bright, lab, n, s.to_string())
    };
    let pix = pixel_lists(&lab, n);
    let min_area = p.min_area_px.max(1);
    let detect = mask(&img.data, bg + 0.5 * (fg - bg), bright);
    let (rel, f_contact) = if clip.is_none() {
        rel_sizes(&detect, &pix, img.w, img.h, min_area)
    } else {
        (vec![f64::INFINITY; n + 1], 0.0)
    };
    let keep_pix = p.save_masks || (p.selection_test && clip.is_none());
    let (comps, nominal_pix): (Vec<Sweep>, Vec<Option<Vec<usize>>>) = (1..=n)
        .into_par_iter()
        .filter(|&l| pix[l].len() >= min_area)
        .map(|l| {
            let r = local_sweep(&img, &lab, l as u32, &pix[l], bright, &fracs, bg, clip);
            let c: Vec<Option<Particle>> = r
                .per_fraction
                .into_iter()
                .map(|q| {
                    q.filter(|q| q.area_px >= min_area).map(|mut q| {
                        q.rel_size = rel[l];
                        q
                    })
                })
                .collect();
            (c, if keep_pix { r.nominal_pixels } else { None })
        })
        .unzip();
    let n_leaked = comps.iter().filter(|c| c[NOMINAL].is_none()).count();

    // Splitting sensitivity: re-segment with a stricter and a looser neck
    // criterion and keep the raw 50 % ECDs (nm) of the included particles.
    let alt_split: Vec<Vec<f64>> = if p.split_touching && clip.is_none() && p.neck_range > 0.0 {
        let detect = mask(&img.data, bg + 0.5 * (fg - bg), bright);
        [p.neck_ratio - p.neck_range, p.neck_ratio + p.neck_range]
            .iter()
            .map(|&nr| {
                let nr = nr.clamp(0.3, 0.99);
                let (lab2, n2) = crate::split::split(&detect, img.w, img.h, nr, 2.0);
                let pix2 = pixel_lists(&lab2, n2);
                let rel2 = rel_sizes(&detect, &pix2, img.w, img.h, min_area).0;
                (1..=n2)
                    .into_par_iter()
                    .filter(|&l| pix2[l].len() >= min_area)
                    .filter_map(|l| {
                        local_sweep(&img, &lab2, l as u32, &pix2[l], bright, &[0.5], bg, None)
                            .per_fraction
                            .pop()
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
    } else {
        Vec::new()
    };
    let z_span = probit(0.5 + p.edge_range) - probit(0.5 - p.edge_range);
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
        comps,
        blur,
        nominal_pix,
        segmentation,
        alt_split,
        detect,
        f_contact,
    })
}

/// Own segmentation labels (watershed split or plain components).
fn own_labels(detect: &[bool], w: usize, h: usize, p: &Params) -> (Vec<u32>, usize) {
    if p.split_touching {
        crate::split::split(detect, w, h, p.neck_ratio, 2.0)
    } else {
        label(detect, w, h)
    }
}

/// Nominal (50 % local edge, no blur correction) particles of an in-memory
/// image with the own segmentation and a fixed polarity. Used by the
/// spike-in selection test.
pub(crate) fn nominal_particles(
    raw: &crate::image_io::GrayImage,
    p: &Params,
    bright: bool,
) -> Vec<Particle> {
    let img = gaussian_blur(raw, p.sigma);
    let t0 = otsu(&img.data);
    let (bg, fg, bright) = levels(&img.data, t0, Some(bright));
    let detect = mask(&img.data, bg + 0.5 * (fg - bg), bright);
    let (lab, n) = own_labels(&detect, img.w, img.h, p);
    let pix = pixel_lists(&lab, n);
    let min_area = p.min_area_px.max(1);
    let rel = rel_sizes(&detect, &pix, img.w, img.h, min_area).0;
    (1..=n)
        .into_par_iter()
        .filter(|&l| pix[l].len() >= min_area)
        .filter_map(|l| {
            local_sweep(&img, &lab, l as u32, &pix[l], bright, &[0.5], bg, None)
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

fn included(q: &Particle, p: &Params) -> bool {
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
fn rel_sizes(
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

struct Selection {
    n_spikes: usize,
    corrected: f64,
    u: f64,
    selective: bool,
    ratio: f64,
    ratio_ci: (f64, f64),
    d10: f64,
    d90: f64,
    json: Value,
}

/// Spike-in recovery over all images (see `selection`).
fn selection_test(results: &[ImageResult], p: &Params, incl_nm: &[f64]) -> Option<Selection> {
    use crate::selection as sl;
    let srt = stats::sorted(incl_nm);
    let (q05, q95) = (
        stats::quantile_sorted(&srt, 0.05),
        stats::quantile_sorted(&srt, 0.95),
    );
    let (d10, d90) = (
        stats::quantile_sorted(&srt, 0.10),
        stats::quantile_sorted(&srt, 0.90),
    );
    let range_nm = (0.5 * q05, 1.5 * q95);
    // Donors: clean included particles (nominal contour), per image.
    let per_img: Vec<(Vec<u32>, Vec<sl::Donor>)> = results
        .par_iter()
        .map(|r| {
            let (w, h) = (r.loaded.image.w, r.loaded.image.h);
            let mut owner = vec![0u32; w * h];
            let mut parts = Vec::new();
            for (k, (c, px)) in r.comps.iter().zip(&r.nominal_pix).enumerate() {
                if let (Some(q), Some(px)) = (c[NOMINAL].as_ref(), px) {
                    let id = k as u32 + 1;
                    for &i in px {
                        owner[i] = id;
                    }
                    if included(q, p) && q.solidity >= 0.97 {
                        parts.push((id, px, q.ecd_px));
                    }
                }
            }
            let d = sl::donors(&r.loaded.image, &owner, &parts, r.level_bg, r.level_fg);
            (owner, d)
        })
        .collect();
    let pooled: Vec<&sl::Donor> = per_img.iter().flat_map(|x| x.1.iter()).collect();
    if pooled.len() < 3 {
        return None;
    }
    // At least MIN_SPIKES spikes in total, so that a few images still give
    // the test enough power.
    const MIN_SPIKES: usize = 400;
    let per_round = p.spikes_per_image * results.len();
    let rounds = p
        .spike_rounds
        .max(MIN_SPIKES.div_ceil(per_round.max(1)))
        .min(MAX_SPIKE_ROUNDS);
    let tasks: Vec<(usize, usize)> = (0..results.len())
        .flat_map(|i| (0..rounds).map(move |k| (i, k)))
        .collect();
    let outcomes: Vec<sl::Outcome> = tasks
        .par_iter()
        .flat_map(|&(i, k)| {
            let r = &results[i];
            let own: Vec<&sl::Donor> = per_img[i].1.iter().collect();
            let donors = if own.len() >= 3 { own } else { pooled.clone() };
            let min_d = 2.0 * (2.0 * p.min_area_px.max(1) as f64 / std::f64::consts::PI).sqrt();
            let rng_px = (
                (range_nm.0 / r.pixel_size_nm).max(min_d),
                range_nm.1 / r.pixel_size_nm,
            );
            let seed = p.seed ^ (0x5851_F42D_4C95_7F2D_u64.wrapping_mul((i * 1009 + k + 1) as u64));
            sl::run_round(
                &r.loaded.image,
                &r.detect,
                &donors,
                p,
                r.bright,
                r.pixel_size_nm,
                rng_px,
                r.f_contact,
                seed,
            )
        })
        .collect();
    if outcomes.len() < 30 {
        return None;
    }
    let f_contact = results.iter().map(|r| r.f_contact).sum::<f64>() / results.len() as f64;
    let refs: Vec<&sl::Outcome> = outcomes.iter().collect();
    let cap = sl::fit_capture(&refs, f_contact)?;
    let (corrected, n_eff) = sl::ipw_mean(&cap, incl_nm);
    let m = stats::mean(incl_nm);
    let (p10, p90) = (cap.p(d10), cap.p(d90));
    let ratio = p90 / p10.max(1e-9);
    // Bootstrap over spikes for the capture ratio (deterministic).
    let mut rng = stats::Rng::new(p.seed ^ 0xC0FF_EE00);
    let mut boot: Vec<f64> = (0..200)
        .filter_map(|_| {
            let rs: Vec<&sl::Outcome> = (0..outcomes.len())
                .map(|_| &outcomes[rng.below(outcomes.len())])
                .collect();
            let c = sl::fit_capture(&rs, f_contact)?;
            Some((c.p(d90) / c.p(d10).max(1e-9)).ln())
        })
        .collect();
    boot.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let (r_lo, r_hi) = if boot.len() >= 50 {
        (
            stats::quantile_sorted(&boot, 0.025).exp(),
            stats::quantile_sorted(&boot, 0.975).exp(),
        )
    } else {
        (f64::NAN, f64::NAN)
    };
    let selective = (r_lo > 1.0 && ratio > 1.5) || (r_hi < 1.0 && ratio < 1.0 / 1.5);
    let yy: Vec<bool> = outcomes.iter().map(|o| o.recovered).collect();
    // Recovery in 8 log-spaced size bins.
    let (l0, l1) = (range_nm.0.ln(), range_nm.1.ln());
    let bins: Vec<Value> = (0..8)
        .filter_map(|j| {
            let (lo, hi) = (
                (l0 + (l1 - l0) * j as f64 / 8.0).exp(),
                (l0 + (l1 - l0) * (j + 1) as f64 / 8.0).exp(),
            );
            let v: Vec<bool> = outcomes
                .iter()
                .filter(|o| o.d_true_nm >= lo && o.d_true_nm < hi)
                .map(|o| o.recovered)
                .collect();
            (!v.is_empty()).then(|| {
                json!({"d_lo_nm": lo, "d_hi_nm": hi, "n": v.len(),
                "recovered_fraction": v.iter().filter(|&&x| x).count() as f64 / v.len() as f64})
            })
        })
        .collect();
    let n_rec = yy.iter().filter(|&&x| x).count();
    let n_contact = outcomes.iter().filter(|o| o.contact).count();
    let lg = |x: (f64, f64, f64)| json!({"a": x.0, "b_per_ln_nm": x.1, "se_b": x.2});
    let json = json!({
        "method": "spike-in recovery: clean particles rescaled to log-uniform sizes and pasted back (in agglomerates with the image's agglomerated-foreground fraction, else on background); re-segmented; recovered = included particle within 0.35 R of the spike centre with ECD within ±30 %",
        "n_spikes": outcomes.len(), "rounds": rounds, "min_spikes": MIN_SPIKES, "n_recovered": n_rec, "n_in_contact": n_contact,
        "agglomerated_foreground_fraction_mean": f_contact,
        "size_range_nm": [range_nm.0, range_nm.1],
        "recovery_by_size": bins,
        "capture_model": {"form": "p(D) = f * logistic_contact(ln D) + (1 - f) * logistic_isolated(ln D)",
                          "f": cap.f, "contact": lg(cap.contact), "isolated": cap.isolated.map(lg)},
        "capture_probability_at_d10": p10, "capture_probability_at_d90": p90,
        "capture_ratio_d90_d10": ratio, "capture_ratio_ci95": [r_lo, r_hi],
        "raw_mean_nm": m, "capture_weighted_mean_nm": corrected, "effective_n_weighted": n_eff,
        "p_floor": sl::P_FLOOR,
        "size_selective": selective,
        "criterion": "size-selective when the capture ratio p(D90)/p(D10) (D10, D90 of the included particles) is beyond 1.5 (or 1/1.5) and its 95 % bootstrap interval (200 resamples of the spikes) excludes 1",
        "note": "the capture-weighted mean is a diagnostic, not a certified correction; |raw - weighted| / sqrt(3) enters the budget as selection_bias"
    });
    Some(Selection {
        n_spikes: outcomes.len(),
        corrected,
        u: (m - corrected).abs() / SQRT3,
        selective,
        ratio,
        ratio_ci: (r_lo, r_hi),
        d10,
        d90,
        json,
    })
}

/// Quote a CSV field when it holds a comma, quote or line break (RFC 4180).
fn csv_field(s: &str) -> String {
    if s.contains([',', '"', '\n', '\r']) {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s.to_string()
    }
}

fn summary_json(s: &Summary) -> Value {
    json!({"mean": s.mean, "sd": s.sd, "median": s.median, "d10": s.d10, "d90": s.d90,
           "geometric_mean": s.gmean, "geometric_sd": s.gsd})
}

pub fn analyze_paths(inputs: &[PathBuf], p: &Params) -> Result<Analysis, String> {
    p.validate()?;
    // With external masks the particles are already separated by the user's
    // tool: a shape filter would only bias the selection, so it is disabled.
    let external = p.masks_dir.is_some();
    let p = &{
        let mut q = p.clone();
        if external {
            q.aggregate_solidity = 0.0;
            q.fragment_ratio = 0.0;
        }
        q
    };
    let paths = collect_paths(inputs)?;
    let results: Vec<ImageResult> = paths
        .par_iter()
        .map(|q| process_image(q, p))
        .collect::<Result<_, _>>()?;
    let n_img = results.len();

    // Nominal particle sets (edge fraction 0.5).
    let groups: Vec<Vec<f64>> = results
        .iter()
        .map(|r| {
            r.nominal()
                .filter(|q| included(q, p))
                .map(|q| q.ecd_px * r.pixel_size_nm)
                .collect()
        })
        .collect();
    let flat: Vec<f64> = groups.iter().flatten().copied().collect();
    let n = flat.len();
    if n < 2 {
        return Err(format!(
            "only {n} measurable particles found; check polarity, pixel size or min area"
        ));
    }
    let nominal_summary = stats::summarize(&flat);
    let m = nominal_summary.mean;

    // 1) Sampling (cluster bootstrap when there are >= 3 images).
    let cluster = n_img >= 3;
    let reps = stats::bootstrap(&groups, cluster, p.bootstrap.max(100), p.seed);
    let u_samp = stats::sd_of(&reps, |s| s.mean);

    // 2) Edge criterion (threshold sweep), rectangular distribution.
    // Paired: the same particles (included at the nominal criterion and
    // measurable at every fraction) are followed across the sweep.
    let fracs = edge_fractions(p.edge_range);
    //
    // With the Gaussian edge model, every fraction f gives its own estimate
    // of the true diameter: D(f) + 2 sigma probit(f) + sigma^2 / R(f). For a
    // truly Gaussian edge these agree; their spread measures how far the real
    // edge profile departs from the model (rims, halos, asymmetric edges).
    // Particles outside the model's validity keep their raw sweep values.
    type Paired<'a> = (f64, &'a Sweep, Option<(f64, f64)>);
    let paired: Vec<Paired> = results
        .iter()
        .flat_map(|r| {
            r.comps
                .iter()
                .zip(&r.blur)
                .filter(|(c, _)| {
                    c.iter().all(|q| q.is_some()) && included(c[NOMINAL].as_ref().unwrap(), p)
                })
                .map(move |(c, b)| (r.pixel_size_nm, c, *b))
        })
        .collect();
    let model_d = |c: &Vec<Option<Particle>>, b: Option<(f64, f64)>, k: usize| -> f64 {
        let q = c[k].as_ref().unwrap();
        match b {
            Some((sg, d)) if p.blur_correction && d > 0.0 => {
                q.ecd_px + 2.0 * sg * probit(fracs[k]) + sg * sg / (q.ecd_px / 2.0)
            }
            _ => q.ecd_px,
        }
    };
    let sweep_info: Vec<(f64, usize, f64, f64)> = (0..SWEEP_STEPS)
        .map(|k| {
            let raw: Vec<f64> = paired
                .iter()
                .map(|(s, c, _)| c[k].as_ref().unwrap().ecd_px * s)
                .collect();
            let model: Vec<f64> = paired
                .iter()
                .map(|(s, c, b)| model_d(c, *b, k) * s)
                .collect();
            let mn = |v: &Vec<f64>| {
                if v.is_empty() {
                    f64::NAN
                } else {
                    stats::mean(v)
                }
            };
            (fracs[k], raw.len(), mn(&raw), mn(&model))
        })
        .collect();
    let sweep_means: Vec<f64> = sweep_info
        .iter()
        .map(|s| s.3)
        .filter(|x| x.is_finite())
        .collect();
    let (smin, smax) = sweep_means
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| {
            (a.min(x), b.max(x))
        });
    // The term needs particles measurable at every edge fraction; without
    // them it cannot be evaluated and the result is not certified.
    let edge_ok = paired.len() >= 2 && sweep_means.len() == SWEEP_STEPS;
    let u_edge = if edge_ok {
        (smax - smin) / (2.0 * SQRT3)
    } else {
        0.0
    };

    // 3) Diameter definition: ECD vs mean Feret on the same contours.
    let feret_mean: Vec<f64> = results
        .iter()
        .flat_map(|r| {
            r.nominal()
                .filter(|q| included(q, p))
                .map(move |q| 0.5 * (q.feret_max_px + q.feret_min_px) * r.pixel_size_nm)
        })
        .collect();
    let m_feret = stats::mean(&feret_mean);
    let u_def = (m - m_feret).abs() / (2.0 * SQRT3);

    // 3b) Blur-curvature correction: known to about ±50 % (rectangular).
    let blur_incl: Vec<(f64, f64, f64)> = results
        .iter()
        .flat_map(|r| {
            r.comps.iter().zip(&r.blur).filter_map(move |(c, b)| {
                let q = c[NOMINAL].as_ref()?;
                let (sg, d) = (*b)?;
                included(q, p).then_some((sg, d * r.pixel_size_nm, q.ecd_px / 2.0))
            })
        })
        .collect();
    let mean_corr = if blur_incl.is_empty() {
        0.0
    } else {
        blur_incl.iter().map(|x| x.1).sum::<f64>() / blur_incl.len() as f64
    };
    let u_blur = 0.5 * mean_corr / SQRT3;
    let blur_sigma_med = stats::quantile_sorted(
        &stats::sorted(&blur_incl.iter().map(|x| x.0).collect::<Vec<_>>()),
        0.5,
    );
    let n_uncorrected = blur_incl.iter().filter(|x| x.2 < 3.0 * x.0).count();

    // 3c) Touching particles: sensitivity of the mean to the aggregate
    // (solidity) cut-off. Zero when all particles are isolated.
    let mean_at = |cut: f64, fr: f64| -> Option<f64> {
        let v: Vec<f64> = results
            .iter()
            .flat_map(|r| {
                r.nominal()
                    .filter(move |q| isolated(q, cut, fr))
                    .map(move |q| q.ecd_px * r.pixel_size_nm)
            })
            .collect();
        (v.len() >= 2).then(|| stats::mean(&v))
    };
    let fr = p.fragment_ratio;
    let mut cuts = vec![(0.90, fr), (p.aggregate_solidity, fr), (0.99, fr)];
    if fr > 0.0 {
        cuts.push((p.aggregate_solidity, 0.10));
        cuts.push((p.aggregate_solidity, 0.20));
    }
    let cut_means: Vec<f64> = cuts.iter().filter_map(|&(c, f)| mean_at(c, f)).collect();
    let (cmin, cmax) = cut_means
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| {
            (a.min(x), b.max(x))
        });
    let u_touch = if cut_means.len() >= 2 {
        (cmax - cmin) / (2.0 * SQRT3)
    } else {
        0.0
    };

    // 3d) Particle splitting: mean raw ECD at neck ratio -/0/+ neck_range.
    let raw_nominal: Vec<f64> = results
        .iter()
        .flat_map(|r| {
            r.comps
                .iter()
                .filter_map(|c| c[NOMINAL].as_ref())
                .filter(|q| included(q, p))
                .map(move |q| q.ecd_px * r.pixel_size_nm)
        })
        .collect();
    let mut split_means = vec![stats::mean(&raw_nominal)];
    for k in 0..2 {
        let v: Vec<f64> = results
            .iter()
            .flat_map(|r| r.alt_split.get(k).cloned().unwrap_or_default())
            .collect();
        if v.len() >= 2 {
            split_means.push(stats::mean(&v));
        }
    }
    let (spmin, spmax) = split_means
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| {
            (a.min(x), b.max(x))
        });
    let u_split = if split_means.len() >= 2 {
        (spmax - spmin) / (2.0 * SQRT3)
    } else {
        0.0
    };

    // 3e) Size-selective capture (spike-in recovery), own segmentation only.
    let sel = if p.selection_test && !external && p.spike_rounds > 0 && p.spikes_per_image > 0 {
        selection_test(&results, p, &flat)
    } else {
        None
    };

    // 4) Calibration (pixel size).
    let max_disc = results
        .iter()
        .filter_map(|r| r.scale_discrepancy)
        .fold(0.0, f64::max);
    let cal_rel = p.cal_rel_u.max(max_disc / SQRT3);
    let u_cal = m * cal_rel;

    let mut terms: Vec<(&str, &str, f64, String)> = vec![
        (
            "sampling",
            "A",
            u_samp,
            if cluster {
                format!(
                    "cluster bootstrap over {n_img} images ({} replicates)",
                    reps.len()
                )
            } else {
                format!(
                    "particle bootstrap ({} replicates); between-image variability NOT assessed",
                    reps.len()
                )
            },
        ),
        (
            "edge_criterion",
            "B",
            u_edge,
            if edge_ok {
                format!(
                    "local edge threshold swept from {:.0} % to {:.0} % ({} paired particles); spread of edge-model diameters; rectangular",
                    100.0 * (0.5 - p.edge_range),
                    100.0 * (0.5 + p.edge_range),
                    paired.len()
                )
            } else {
                "NOT EVALUATED: fewer than 2 particles could be measured at every edge fraction"
                    .to_string()
            },
        ),
        (
            "calibration",
            "B",
            u_cal,
            format!("relative pixel-size uncertainty {:.2} %", 100.0 * cal_rel),
        ),
    ];
    if p.blur_correction {
        terms.push((
            "blur_correction",
            "B",
            u_blur,
            if blur_sigma_med.is_finite() {
                format!("mean correction +{mean_corr:.3} nm (sigma^2/R, effective blur sigma {blur_sigma_med:.2} px); ±50 % rectangular")
            } else {
                "no particle with a measurable blur; no correction applied".to_string()
            },
        ));
    }
    if !external && p.split_touching && p.neck_range > 0.0 {
        terms.push((
            "particle_splitting",
            "B",
            u_split,
            format!(
                "mean ECD with neck ratio {:.2} / {:.2} / {:.2} (watershed cut criterion); rectangular",
                (p.neck_ratio - p.neck_range).clamp(0.3, 0.99),
                p.neck_ratio,
                (p.neck_ratio + p.neck_range).clamp(0.3, 0.99)
            ),
        ));
    }
    if let Some(s) = &sel {
        terms.push((
            "selection_bias",
            "B",
            s.u,
            format!(
                "spike-in recovery ({} spikes): raw mean {m:.2} nm vs capture-weighted mean {:.2} nm (1/p, p >= {}); bias not corrected; rectangular",
                s.n_spikes, s.corrected, crate::selection::P_FLOOR
            ),
        ));
    }
    if !external {
        terms.push((
        "touching_particles",
        "B",
        u_touch,
        if p.fragment_ratio > 0.0 {
            format!("mean ECD with aggregate cut-off solidity 0.90 / {:.2} / 0.99 and fragment ratio 0.10 / {:.2} / 0.20; rectangular", p.aggregate_solidity, p.fragment_ratio)
        } else {
            format!("mean ECD with aggregate cut-off solidity 0.90 / {:.2} / 0.99; rectangular", p.aggregate_solidity)
        },
    ));
    }
    if p.include_definitional {
        terms.push((
            "diameter_definition",
            "B",
            u_def,
            format!("ECD {m:.3} nm vs mean Feret {m_feret:.3} nm; rectangular"),
        ));
    }
    // Reasons why the budget is incomplete (the result is then not certified).
    let mut incomplete: Vec<String> = Vec::new();
    if !edge_ok {
        incomplete.push("edge-criterion term could not be evaluated (no particle measurable across the whole edge sweep; particles too small or contours leaking)".into());
    }
    for t in &terms {
        if !(t.2.is_finite() && t.2 >= 0.0) {
            incomplete.push(format!("{} term is not a finite number", t.0));
        }
    }
    if !(m.is_finite() && m > 0.0) {
        return Err(format!(
            "mean diameter is not a positive finite number ({m})"
        ));
    }
    for t in terms.iter_mut() {
        if !t.2.is_finite() {
            t.2 = 0.0;
        }
    }
    let uc = terms.iter().map(|t| t.2 * t.2).sum::<f64>().sqrt();
    // Coverage factor: the sampling term is Type A with nu = (images - 1)
    // for the cluster bootstrap or (particles - 1) otherwise; Type B terms
    // count as exact. Welch-Satterthwaite gives nu_eff and k = t95(nu_eff),
    // never below the conventional k = 2.
    let nu_samp = if cluster {
        (n_img - 1) as f64
    } else {
        (n - 1) as f64
    };
    let nu_eff = if u_samp > 0.0 && uc > 0.0 {
        (uc.powi(4) / (u_samp.powi(4) / nu_samp)).min(1e9)
    } else {
        f64::INFINITY
    };
    let k_cov = stats::t95(nu_eff).max(2.0);
    let big_u = k_cov * uc;
    let dominant = terms
        .iter()
        .max_by(|a, b| a.2.total_cmp(&b.2))
        .map(|t| t.0)
        .unwrap_or("none");
    let budget: Vec<Value> = terms
        .iter()
        .map(|t| {
            json!({"source": t.0, "type": t.1, "u_nm": t.2,
                   "contribution_percent": if uc > 0.0 { 100.0 * t.2 * t.2 / (uc * uc) } else { 0.0 },
                   "basis": t.3})
        })
        .collect();

    // Recommendation for the sampling term.
    let ratio = (u_samp / (p.target_rel * m)).powi(2);
    let n_req = (n as f64 * ratio).ceil() as usize;
    let img_req = (n_img as f64 * ratio).ceil() as usize;

    // Warnings.
    let mut warnings = Vec::new();
    if external {
        warnings.push("external segmentation used: separation of touching particles is the responsibility of that tool and is not in the budget".to_string());
    }
    let all_nominal: Vec<Particle> = results.iter().flat_map(|r| r.nominal()).collect();
    let n_edge = all_nominal.iter().filter(|q| q.touches_edge).count();
    let n_agg = all_nominal
        .iter()
        .filter(|q| !q.touches_edge && q.solidity < p.aggregate_solidity)
        .count();
    let n_frag = all_nominal
        .iter()
        .filter(|q| {
            !q.touches_edge && q.solidity >= p.aggregate_solidity && q.rel_size < p.fragment_ratio
        })
        .count();
    if n < 500 {
        warnings.push(format!("only {n} particles measured; several hundred are commonly recommended for size distributions"));
    }
    if !cluster {
        warnings.push("fewer than 3 images: between-image (field-of-view) variability is not included in the sampling term".into());
    }
    let agg_frac = n_agg as f64 / (n + n_agg).max(1) as f64;
    if agg_frac > 0.10 {
        warnings.push(format!(
            "{:.0} % of objects were excluded as aggregates/touching particles; the result may be biased towards isolated particles",
            100.0 * agg_frac
        ));
    }
    if n_frag > 0 {
        warnings.push(format!(
            "{n_frag} small segments were excluded as watershed fragments of larger particles (smaller than {:.0} % of the largest segment in the same agglomerate)",
            100.0 * p.fragment_ratio
        ));
    }
    let med_px = {
        let v: Vec<f64> = results
            .iter()
            .flat_map(|r| r.nominal().filter(|q| included(q, p)).map(|q| q.ecd_px))
            .collect();
        stats::quantile_sorted(&stats::sorted(&v), 0.5)
    };
    if med_px < 10.0 {
        warnings.push(format!(
            "median particle is only {med_px:.1} px across; digitisation and blur dominate — use higher magnification"
        ));
    }
    if results
        .iter()
        .any(|r| r.scale_source.starts_with("user value (no metadata"))
    {
        warnings.push("pixel size supplied by the user without metadata to cross-check it".into());
    }
    if max_disc > 0.01 {
        warnings.push(format!(
            "user pixel size differs from metadata by up to {:.1} %; calibration uncertainty enlarged accordingly",
            100.0 * max_disc
        ));
    }
    if p.blur_correction && n_uncorrected > blur_incl.len() / 10 {
        warnings.push(format!(
            "{n_uncorrected} particles are smaller than 3x the blur (R < 3 sigma) and were not blur-corrected; their size is less reliable"
        ));
    }
    if let Some(s) = &sel {
        if s.selective {
            warnings.push(format!(
                "size-selective capture: spikes of {:.0} nm were recovered {:.1}x as often as spikes of {:.0} nm (D90 vs D10); the mean of the captured particles is biased and the result is NOT certified — trace the particles with another tool and use --masks",
                s.d90, s.ratio, s.d10
            ));
        } else if s.ratio > 1.5 || s.ratio < 1.0 / 1.5 {
            warnings.push(format!(
                "selection test inconclusive: capture ratio D90/D10 = {:.2} but its 95 % interval ({:.2}-{:.2}) includes 1; the selection_bias term is kept in the budget — use more images or --spike-rounds to decide",
                s.ratio, s.ratio_ci.0, s.ratio_ci.1
            ));
        }
    } else if p.selection_test && !external {
        warnings.push("selection test skipped (too few clean particles to use as spikes)".into());
    }
    for r in &incomplete {
        warnings.push(format!(
            "incomplete uncertainty budget: {r}; the result is NOT certified"
        ));
    }
    if edge_ok && 2 * paired.len() < n {
        warnings.push(format!(
            "the edge-criterion term rests on {} of {n} particles (the others could not be measured at every edge fraction)",
            paired.len()
        ));
    }
    if n_edge > 0 {
        warnings.push(format!(
            "{n_edge} particles touching the image border were excluded (this slightly favours small particles)"
        ));
    }

    let inputs: Vec<Value> = results
        .iter()
        .map(|r| {
            json!({"file": r.loaded.file_name, "sha256": r.loaded.sha256,
                   "width_px": r.loaded.image.w, "height_px_analyzed": r.loaded.image.h,
                   "pixel_size_nm": r.pixel_size_nm, "scale_source": r.scale_source, "segmentation": r.segmentation,
                   "particles_bright": r.bright, "otsu_threshold": r.otsu, "unclosed_contours": r.n_leaked,
                   "background_level": r.level_bg, "particle_level": r.level_fg,
                   "particles_included": r.nominal().filter(|q| included(q, p)).count(),
                   "notes": r.loaded.notes})
        })
        .collect();
    let params = json!({
        "pixel_size_nm_override": p.pixel_size_nm, "polarity": format!("{:?}", p.polarity),
        "gaussian_sigma_px": p.sigma, "min_area_px": p.min_area_px,
        "calibration_relative_u": p.cal_rel_u, "edge_fraction_range": p.edge_range,
        "crop_bottom_px": p.crop_bottom, "bootstrap_replicates": p.bootstrap, "seed": p.seed,
        "target_relative_sampling_u": p.target_rel, "aggregate_solidity": p.aggregate_solidity, "fragment_ratio": p.fragment_ratio,
        "include_definitional": p.include_definitional, "blur_correction": p.blur_correction,
        "split_touching": p.split_touching, "neck_ratio": p.neck_ratio, "neck_range": p.neck_range,
        "selection_test": p.selection_test, "spike_rounds": p.spike_rounds, "spikes_per_image": p.spikes_per_image,
        "external_masks": p.masks_dir.is_some(),
        "feret_correction_px": crate::measure::FERET_CORRECTION_PX,
    });
    let selective = sel.as_ref().map(|s| s.selective).unwrap_or(false);
    let u_rest = k_cov
        * terms
            .iter()
            .filter(|t| t.0 != "selection_bias")
            .map(|t| t.2 * t.2)
            .sum::<f64>()
            .sqrt();
    let range = sel
        .as_ref()
        .map(|s| (m.min(s.corrected) - u_rest, m.max(s.corrected) + u_rest));
    let statement = if selective {
        let (lo, hi) = range.unwrap();
        format!(
            "NOT CERTIFIED (size-selective capture). Mean ECD of the captured particles = {:.2} nm; population mean estimated between {lo:.1} and {hi:.1} nm (raw and capture-weighted means ± U without the selection term); N = {n} particles in {n_img} image(s)",
            m
        )
    } else if !incomplete.is_empty() {
        format!(
            "NOT CERTIFIED (incomplete uncertainty budget). Mean ECD = {:.2} nm; U = {:.2} nm (k = {:.2}) covers only the evaluated terms; N = {n} particles in {n_img} image(s)",
            m, big_u, k_cov
        )
    } else {
        format!(
            "Mean ECD = {:.2} nm ± {:.2} nm (U, k = {:.2}, approx. 95 % coverage); N = {n} particles in {n_img} image(s)",
            m, big_u, k_cov
        )
    };
    let certified = !selective && incomplete.is_empty();
    let core = json!({
        "tool": "PartiCert", "version": VERSION, "schema_version": CERTIFICATE_SCHEMA_VERSION,
        "measurand": "arithmetic mean equivalent circular diameter (ECD) of isolated particles not touching the image border",
        "inputs": inputs, "parameters": params,
        "result": {"mean_ecd_nm": m, "combined_standard_uncertainty_nm": uc,
                   "expanded_uncertainty_nm": big_u, "coverage_factor": k_cov,
                   "effective_degrees_of_freedom": if nu_eff.is_finite() && nu_eff < 1e9 { json!(nu_eff) } else { Value::Null },
                   "relative_expanded_uncertainty_percent": 100.0 * big_u / m,
                   "n_particles": n, "n_images": n_img, "certified": certified,
                   "budget_complete": incomplete.is_empty(),
                   "population_mean_range_nm": if selective { json!([range.unwrap().0, range.unwrap().1]) } else { Value::Null },
                   "statement": statement},
        "selection_test": sel.as_ref().map(|s| s.json.clone()),
        "uncertainty_budget": budget, "dominant_source": dominant,
        "distribution_nm": {
            "nominal": summary_json(&nominal_summary),
            "ci95_mean": stats::ci95(&reps, |s| s.mean),
            "ci95_median": stats::ci95(&reps, |s| s.median),
            "ci95_sd": stats::ci95(&reps, |s| s.sd),
            "ci95_geometric_sd": stats::ci95(&reps, |s| s.gsd),
            "note": "confidence intervals reflect sampling only"
        },
        "edge_sweep": sweep_info.iter().map(|s| json!({"edge_fraction": s.0, "n_paired_particles": s.1,
                                                        "mean_ecd_raw_nm": s.2, "mean_ecd_edge_model_nm": s.3})).collect::<Vec<_>>(),
        "recommendation": {
            "target_relative_sampling_u_percent": 100.0 * p.target_rel,
            "particles_needed": n_req,
            "images_needed": if cluster { Some(img_req) } else { None },
            "note": "assumes the same per-image particle density and variability"
        },
        "excluded": {"touching_border": n_edge, "aggregates": n_agg, "fragments": n_frag},
        "resolution": {"effective_blur_sigma_px_median": blur_sigma_med,
                       "mean_blur_correction_nm": mean_corr,
                       "particles_not_blur_corrected": n_uncorrected},
        "warnings": warnings,
    });
    let canonical = serde_json::to_string(&core).map_err(|e| e.to_string())?;
    let result_hash = format!("{:x}", Sha256::digest(canonical.as_bytes()));
    let mut certificate = core;
    certificate["result_hash"] = json!(result_hash);
    certificate["generated_unix_time"] = json!(std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0));

    // Particle table (nominal edge criterion).
    let mut csv = String::from(
        "image,label,x_px,y_px,area_px,ecd_nm,feret_max_nm,feret_min_nm,aspect_ratio,solidity,rel_size,touches_border,aggregate,fragment,included\n",
    );
    for r in &results {
        let s = r.pixel_size_nm;
        let fname = csv_field(&r.loaded.file_name);
        for q in r.nominal() {
            let _ = writeln!(
                csv,
                "{},{},{:.2},{:.2},{},{:.4},{:.4},{:.4},{:.4},{:.4},{:.3},{},{},{},{}",
                fname,
                q.label,
                q.cx,
                q.cy,
                q.area_px,
                q.ecd_px * s,
                q.feret_max_px * s,
                q.feret_min_px * s,
                if q.feret_min_px > 0.0 {
                    q.feret_max_px / q.feret_min_px
                } else {
                    f64::NAN
                },
                q.solidity,
                q.rel_size.min(999.0),
                q.touches_edge,
                !q.touches_edge && q.solidity < p.aggregate_solidity,
                !q.touches_edge
                    && q.solidity >= p.aggregate_solidity
                    && q.rel_size < p.fragment_ratio,
                included(&q, p)
            );
        }
    }

    // Human-readable summary.
    let mut sum = String::new();
    let _ = writeln!(sum, "PartiCert {VERSION} — measurement certificate\n");
    let _ = writeln!(sum, "{statement}");
    let _ = writeln!(
        sum,
        "Relative expanded uncertainty: {:.1} %\n",
        100.0 * big_u / m
    );
    let _ = writeln!(sum, "Uncertainty budget (standard uncertainties):");
    for t in &terms {
        let _ = writeln!(
            sum,
            "  {:<20} {:>9.3} nm  {:>5.1} %   {}",
            t.0,
            t.2,
            if uc > 0.0 {
                100.0 * t.2 * t.2 / (uc * uc)
            } else {
                0.0
            },
            t.3
        );
    }
    let _ = writeln!(sum, "  {:<20} {:>9.3} nm", "combined (k=1)", uc);
    let _ = writeln!(sum, "\nDominant source: {dominant}");
    let _ = writeln!(
        sum,
        "Distribution: SD {:.2} nm, median {:.2} nm, D10 {:.2} nm, D90 {:.2} nm, GSD {:.3}",
        nominal_summary.sd,
        nominal_summary.median,
        nominal_summary.d10,
        nominal_summary.d90,
        nominal_summary.gsd
    );
    let _ = writeln!(
        sum,
        "To reach {:.1} % relative sampling uncertainty: ~{n_req} particles{}",
        100.0 * p.target_rel,
        if cluster {
            format!(" (~{img_req} images)")
        } else {
            String::new()
        }
    );
    if !warnings.is_empty() {
        let _ = writeln!(sum, "\nWarnings:");
        for w in &warnings {
            let _ = writeln!(sum, "  - {w}");
        }
    }
    let _ = writeln!(sum, "\nresult_hash: {result_hash}");

    let label_images = if p.save_masks {
        results
            .iter()
            .map(|r| {
                let (w, h) = (r.loaded.image.w, r.loaded.image.h);
                let mut img = vec![0u16; w * h];
                for (c, px) in r.comps.iter().zip(&r.nominal_pix) {
                    if let (Some(q), Some(px)) = (c[NOMINAL].as_ref(), px) {
                        for &i in px {
                            img[i] = q.label.min(u16::MAX as u32) as u16;
                        }
                    }
                }
                let stem = Path::new(&r.loaded.file_name)
                    .file_stem()
                    .map(|s| s.to_string_lossy().into_owned())
                    .unwrap_or_default();
                (stem, w, h, img)
            })
            .collect()
    } else {
        Vec::new()
    };
    Ok(Analysis {
        label_images,
        certificate,
        particles_csv: csv,
        summary: sum,
    })
}

impl Analysis {
    pub fn write(&self, out_dir: &Path) -> Result<(), String> {
        std::fs::create_dir_all(out_dir).map_err(|e| e.to_string())?;
        let w =
            |name: &str, s: &str| std::fs::write(out_dir.join(name), s).map_err(|e| e.to_string());
        w(
            "certificate.json",
            &serde_json::to_string_pretty(&self.certificate).map_err(|e| e.to_string())?,
        )?;
        w("particles.csv", &self.particles_csv)?;
        for (stem, wd, ht, lab) in &self.label_images {
            let f = std::fs::File::create(out_dir.join(format!("{stem}_labels.tif")))
                .map_err(|e| e.to_string())?;
            tiff::encoder::TiffEncoder::new(std::io::BufWriter::new(f))
                .and_then(|mut e| {
                    e.write_image::<tiff::encoder::colortype::Gray16>(*wd as u32, *ht as u32, lab)
                })
                .map_err(|e| e.to_string())?;
        }
        w("summary.txt", &self.summary)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::testutil::{tmpdir, write, Scene};

    fn synth(dir: &Path, name: &str, r: f64, n: usize, seed: u64) -> PathBuf {
        write(
            dir,
            name,
            &Scene {
                r,
                n,
                seed,
                ..Scene::default()
            },
        )
        .0
    }

    #[test]
    fn probit_matches_known_quantiles() {
        for &(p, z) in &[
            (0.5, 0.0),
            (0.975, 1.959_963_985),
            (0.65, 0.385_320_466),
            (0.01, -2.326_347_874),
        ] {
            assert!((probit(p) - z).abs() < 1e-6, "probit({p}) = {}", probit(p));
        }
    }

    #[test]
    fn invalid_parameters_are_rejected() {
        let ok = Params::default();
        assert!(ok.validate().is_ok());
        let bad: Vec<Params> = vec![
            Params {
                edge_range: 0.0,
                ..Params::default()
            },
            Params {
                edge_range: 0.6,
                ..Params::default()
            },
            Params {
                target_rel: 0.0,
                ..Params::default()
            },
            Params {
                sigma: f32::NAN,
                ..Params::default()
            },
            Params {
                cal_rel_u: -0.1,
                ..Params::default()
            },
            Params {
                aggregate_solidity: 1.5,
                ..Params::default()
            },
            Params {
                neck_ratio: 5.0,
                ..Params::default()
            },
            Params {
                pixel_size_nm: Some(f64::INFINITY),
                ..Params::default()
            },
            Params {
                pixel_size_nm: Some(0.0),
                ..Params::default()
            },
            Params {
                spikes_per_image: MAX_SPIKES_PER_IMAGE + 1,
                ..Params::default()
            },
        ];
        for p in bad {
            assert!(p.validate().is_err(), "accepted {p:?}");
        }
    }

    #[test]
    fn csv_fields_are_quoted() {
        assert_eq!(csv_field("a.tif"), "a.tif");
        assert_eq!(csv_field("a,b.tif"), "\"a,b.tif\"");
        assert_eq!(csv_field("a\"b.tif"), "\"a\"\"b.tif\"");
    }

    #[test]
    fn end_to_end_recovers_known_diameter() {
        let d = tmpdir("e2e");
        let r = 10.0;
        let paths: Vec<PathBuf> = (0..3)
            .map(|i| synth(&d, &format!("s{i}.tif"), r, 20, 7 + i))
            .collect();
        let p = Params {
            pixel_size_nm: Some(2.0),
            bootstrap: 300,
            ..Params::default()
        };
        let a = analyze_paths(&paths, &p).unwrap();
        let res = &a.certificate["result"];
        let m = res["mean_ecd_nm"].as_f64().unwrap();
        let u = res["expanded_uncertainty_nm"].as_f64().unwrap();
        let truth = 2.0 * r * 2.0;
        assert!(u.is_finite() && u > 0.0);
        assert!((m - truth).abs() <= u, "mean {m} ± {u} misses {truth}");
        assert_eq!(res["budget_complete"], json!(true));
        assert_eq!(res["certified"], json!(true));
        for t in a.certificate["uncertainty_budget"].as_array().unwrap() {
            let v = t["u_nm"].as_f64().unwrap();
            assert!(v.is_finite() && v >= 0.0, "{t}");
        }
        // Deterministic: the same input gives the same result hash.
        let b = analyze_paths(&paths, &p).unwrap();
        assert_eq!(a.certificate["result_hash"], b.certificate["result_hash"]);
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn unevaluable_edge_term_is_not_certified() {
        // Particles so small that no contour survives the whole edge sweep
        // above min_area: the result must say so instead of reporting inf.
        let d = tmpdir("tiny");
        let path = synth(&d, "t.tif", 2.6, 40, 3);
        let p = Params {
            pixel_size_nm: Some(2.0),
            bootstrap: 200,
            min_area_px: 20,
            ..Params::default()
        };
        match analyze_paths(&[path], &p) {
            Ok(a) => {
                let res = &a.certificate["result"];
                let u = res["expanded_uncertainty_nm"].as_f64().unwrap();
                assert!(u.is_finite());
                if res["budget_complete"] == json!(false) {
                    assert_eq!(res["certified"], json!(false));
                    assert!(res["statement"]
                        .as_str()
                        .unwrap()
                        .starts_with("NOT CERTIFIED"));
                }
            }
            Err(e) => assert!(e.contains("measurable particles"), "{e}"),
        }
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn nan_pixels_are_rejected() {
        let d = tmpdir("nan");
        let path = d.join("n.tif");
        let mut v = vec![10.0f32; 64 * 64];
        v[100] = f32::NAN;
        let f = std::fs::File::create(&path).unwrap();
        tiff::encoder::TiffEncoder::new(std::io::BufWriter::new(f))
            .unwrap()
            .write_image::<tiff::encoder::colortype::Gray32Float>(64, 64, &v)
            .unwrap();
        let e = analyze_paths(
            &[path],
            &Params {
                pixel_size_nm: Some(1.0),
                ..Params::default()
            },
        )
        .err()
        .unwrap();
        assert!(e.contains("NaN"), "{e}");
        std::fs::remove_dir_all(&d).ok();
    }
}
