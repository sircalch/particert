//! End-to-end analysis: images -> particles -> uncertainty budget -> certificate.

use crate::budget::{self, Term};
use crate::image::{collect_paths, included, process_image, ImageResult, NOMINAL};
use crate::measure::Particle;
pub use crate::params::{Params, Polarity, MAX_SPIKES_PER_IMAGE, MAX_SPIKE_ROUNDS};
use crate::selection::selection_test;
use crate::stats::{self, Summary};
use rayon::prelude::*;
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

/// Zone check: fewer particles than this outside the analysis regions
/// and the comparison is not made.
pub const ZONE_MIN_OUTSIDE: usize = 10;

/// Share of the foreground covered by measurable fibre pieces from which an
/// image left in unresolved aggregates may be a fibre mat (an electrospun
/// mat: 0.11; agglomerated BAM TiO2 <= 0.055 in 24 images; nNPipe Pd/C up
/// to 0.06, one image 0.10). A hint, worded as one: it does not separate
/// every case.
pub const FIBRE_HINT: f64 = 0.08;

/// Is the user's analysis region representative of its image? The images
/// that were cropped to a region are measured again whole (same ignored
/// zones and manual corrections), and the included particles whose centre
/// lies outside the region are compared with those measured inside it
/// (Welch difference of means). Verdicts: "consistent" (|d| <= 2 u_d),
/// "differs_slightly" (clear difference, but within U of the result),
/// "selective" (clear difference larger than U: the result describes the
/// region, not the image), "not_checked" (too few particles outside).
fn zone_check(
    paths: &[PathBuf],
    results: &[ImageResult],
    groups: &[Vec<f64>],
    p: &Params,
    big_u: f64,
) -> Option<Value> {
    let regions = crate::regions::load(p.regions_file.as_ref()?).ok()?;
    let crop_of = |r: &ImageResult| regions.get(&r.loaded.file_name).and_then(|g| g.crop);
    let idx: Vec<usize> = (0..results.len())
        .filter(|&i| crop_of(&results[i]).is_some())
        .collect();
    if idx.is_empty() {
        return None;
    }
    let q = Params {
        full_image: true,
        zone_check: false,
        selection_test: false,
        save_masks: false,
        ..p.clone()
    };
    let full: Vec<(usize, Result<ImageResult, String>)> = idx
        .par_iter()
        .map(|&i| (i, process_image(&paths[i], &q)))
        .collect();
    let (mut inside, mut outside) = (Vec::new(), Vec::new());
    let mut n_img = 0;
    for (i, f) in full {
        let c = crop_of(&results[i]).unwrap();
        inside.extend_from_slice(&groups[i]);
        let Ok(f) = f else { continue };
        n_img += 1;
        // Offset of the analysed area (uniform figure margins) in the file.
        let off = f
            .region
            .as_ref()
            .and_then(|j| j["crop"].as_array().cloned())
            .map(|a| (a[0].as_f64().unwrap_or(0.0), a[1].as_f64().unwrap_or(0.0)))
            .unwrap_or((0.0, 0.0));
        for t in f.nominal().filter(|t| included(t, p)) {
            let (x, y) = (t.cx + off.0, t.cy + off.1);
            let in_c = x >= c[0] as f64 && x < c[2] as f64 && y >= c[1] as f64 && y < c[3] as f64;
            if !in_c {
                outside.push(t.ecd_px * f.pixel_size_nm);
            }
        }
    }
    let ms = |v: &[f64]| {
        let n = v.len() as f64;
        let m = v.iter().sum::<f64>() / n;
        let s2 = v.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / (n - 1.0).max(1.0);
        (m, s2)
    };
    let (n_in, n_out) = (inside.len(), outside.len());
    let mut z = json!({
        "images_with_region": idx.len(), "images_remeasured": n_img,
        "n_inside": n_in, "n_outside": n_out,
        "method": "images measured again without the analysis region (same ignored zones and corrections); included particles with their centre outside the region vs those measured inside; Welch difference of mean ECD",
    });
    if n_in < 2 || n_out < ZONE_MIN_OUTSIDE {
        z["verdict"] = json!("not_checked");
        z["note"] = json!(format!(
            "{n_out} measurable particle(s) outside the analysis region(s): too few to compare (at least {ZONE_MIN_OUTSIDE})"
        ));
        return Some(z);
    }
    let ((mi, vi), (mo, vo)) = (ms(&inside), ms(&outside));
    let d = mo - mi;
    let ud = (vi / n_in as f64 + vo / n_out as f64).sqrt();
    let zs = if ud > 0.0 { d / ud } else { 0.0 };
    let verdict = if zs.abs() <= 2.0 {
        "consistent"
    } else if d.abs() <= big_u {
        "differs_slightly"
    } else {
        "selective"
    };
    z["mean_inside_nm"] = json!(mi);
    z["mean_outside_nm"] = json!(mo);
    z["difference_nm"] = json!(d);
    z["u_difference_nm"] = json!(ud);
    z["z"] = json!(zs);
    z["expanded_uncertainty_nm"] = json!(big_u);
    z["verdict"] = json!(verdict);
    let desc = format!(
        "particles outside the analysis region(s) (n = {n_out}, mean ECD {mo:.2} nm) vs inside (n = {n_in}, {mi:.2} nm): difference {d:+.2} nm ({:.1} standard uncertainties)",
        zs.abs()
    );
    match verdict {
        "selective" => z["warning"] = json!(format!(
            "analysis region looks selective: {desc}, larger than U = {big_u:.2} nm. The result describes the chosen region, not the whole image(s): enlarge the region, add images, or state why the region was chosen"
        )),
        "differs_slightly" => z["warning"] = json!(format!(
            "analysis region differs slightly from the rest of the image(s): {desc}, within U = {big_u:.2} nm"
        )),
        _ => z["note"] = json!(format!("analysis region consistent with the rest of the image(s): {desc}")),
    }
    Some(z)
}

/// Version of schema/certificate.schema.json that certificates follow.
pub const CERTIFICATE_SCHEMA_VERSION: &str = "1.0";
/// Monte Carlo draws for the GUM framework check.
const MC_DRAWS: usize = 20_000;
/// Below this many measured particles the sampling term (bootstrap) and
/// the coverage factor are not reliable, and no result is certified.
pub const MIN_CERTIFIED_PARTICLES: usize = 30;
/// Above this share of the measurable foreground area lying in aggregates
/// that could not be separated, most of the material was not measured and
/// the measured particles cannot be shown to represent it: no certificate
/// and no population range. Typical cause: background texture or shading
/// segmented together with the particles.
pub const MAX_UNRESOLVED_AREA_FRACTION: f64 = 0.5;
/// Two size populations: if neighbouring measured sizes (sorted) differ by
/// this factor or more, the objects fall in two groups (one large particle
/// with small specks of dust or texture, particles and debris), and one
/// mean describes neither, provided each group holds a real share (between
/// MIXED_SIZE_SHARE and 1 - MIXED_SIZE_SHARE) of the summed sizes: one or
/// two odd objects among thousands do not move the mean. Validation sets
/// (per image): gaps up to 5.0 (expert SEM), 2.7 (BAM, BBBC039), and up
/// to 10.6 in nNPipe only from 1-2 objects among ~3000.
pub const MIXED_SIZE_GAP: f64 = 8.0;
pub const MIXED_SIZE_SHARE: f64 = 0.1;

/// Largest ratio between neighbouring sorted sizes: (ratio, size below the
/// gap, size above it, number of objects below it).
pub(crate) fn size_gap(x: &[f64]) -> Option<(f64, f64, f64, usize)> {
    let mut v: Vec<f64> = x.iter().copied().filter(|&d| d > 0.0).collect();
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    (1..v.len())
        .map(|i| (v[i] / v[i - 1], v[i - 1], v[i], i))
        .max_by(|a, b| a.0.partial_cmp(&b.0).unwrap())
}
/// The support-film analysis is tried automatically only on images whose
/// contrast / noise at the requested smoothing is below this (grainy
/// support films: amorphous carbon in HRTEM about 3-5).
pub const SUPPORT_AUTO_SNR_BELOW: f64 = 8.0;
/// Relative standard uncertainty of the support-film segmentation (instead
/// of SEGMENTATION_U): the smallest value giving coverage of the expert mean
/// by every certified support-film result in validation (11 results: HRTEM
/// Pd/C and Au/Ge on carbon, nNPipe; noisy SEM scans, Zenodo 10.5281/zenodo.23770920).
pub const SUPPORT_SEGMENTATION_U: f64 = 0.12;
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

pub struct Analysis {
    /// (file stem, width, height, labels) when `save_masks` is set.
    pub label_images: Vec<(String, usize, usize, Vec<u16>)>,
    pub certificate: Value,
    pub particles_csv: String,
    pub summary: String,
    /// Median contrast / noise of the images at the requested smoothing.
    pub(crate) median_snr: f64,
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

/// Analyse the images. When the ordinary analysis leaves most of the
/// foreground in unresolved aggregates (or finds almost nothing), and the
/// images are not AFM data or external masks, the support-film analysis
/// (flattened background, detection beyond the support's noise) is tried
/// and kept if it resolves the foreground.
pub fn analyze_paths(inputs: &[PathBuf], p: &Params) -> Result<Analysis, String> {
    if p.fibres {
        p.validate()?;
        let paths = collect_paths(inputs)?;
        let results: Vec<ImageResult> = paths
            .par_iter()
            .map(|q| process_image(q, p))
            .collect::<Result<_, _>>()?;
        return Ok(crate::fibre_analysis::certificate(results, p));
    }
    if p.support && !p.afm && p.masks_dir.is_none() {
        return support_analysis(inputs, p, None);
    }
    let first = analyze_once(inputs, p, None, None);
    if p.support || !p.auto_support || p.afm || p.masks_dir.is_some() {
        return first;
    }
    let area_frac = |a: &Analysis| {
        a.certificate["unresolved_aggregates"]["area_fraction"]
            .as_f64()
            .unwrap_or(0.0)
    };
    // Only noisy images (the support's grain comparable to the particle
    // contrast): on clean images unresolved aggregates are touching
    // particles, which the support-film threshold does not separate better.
    let before = match &first {
        Ok(a) if area_frac(a) <= MAX_UNRESOLVED_AREA_FRACTION => return first,
        Ok(a) if a.median_snr >= SUPPORT_AUTO_SNR_BELOW => return first,
        Ok(a) => Some(area_frac(a)),
        Err(_) => None,
    };
    let note = match before {
        Some(f) => format!(
            "support-film analysis used automatically: the ordinary analysis left {:.0} % of the detected foreground in unresolved aggregates (textured or unevenly thick support); here the background was flattened and only objects beyond the support's noise were detected (disable with --no-auto-support)",
            100.0 * f
        ),
        None => "support-film analysis used automatically: the ordinary analysis found too few measurable particles; here the background was flattened and only objects beyond the support's noise were detected (disable with --no-auto-support)".to_string(),
    };
    let q = Params {
        support: true,
        ..p.clone()
    };
    match support_analysis(inputs, &q, Some(note)) {
        Ok(b) if area_frac(&b) <= MAX_UNRESOLVED_AREA_FRACTION => Ok(b),
        _ => first,
    }
}

/// Support-film analysis with its threshold term: the detection threshold
/// (k robust SDs of the support) is a choice of the method; the analysis is
/// re-run at k - 1 and k + 1 (without the spike-in test, short bootstrap)
/// and the change of the mean enters the budget.
fn support_analysis(
    inputs: &[PathBuf],
    p: &Params,
    auto_note: Option<String>,
) -> Result<Analysis, String> {
    let mean_at = |k: f32| {
        let q = Params {
            support_k: k,
            selection_test: false,
            zone_check: false,
            bootstrap: p.bootstrap.min(200),
            save_masks: false,
            ..p.clone()
        };
        analyze_once(inputs, &q, None, None)
            .ok()
            .and_then(|a| a.certificate["result"]["mean_ecd_nm"].as_f64())
            .unwrap_or(f64::NAN)
    };
    let (lo, hi) = (mean_at(p.support_k - 1.0), mean_at(p.support_k + 1.0));
    analyze_once(inputs, p, auto_note, Some((lo, hi)))
}

fn analyze_once(
    inputs: &[PathBuf],
    p: &Params,
    auto_note: Option<String>,
    support_means: Option<(f64, f64)>,
) -> Result<Analysis, String> {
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
        .map(|q| crate::prof::time("process_image (total)", || process_image(q, p)))
        .collect::<Result<_, _>>()?;
    let n_img = results.len();

    // Nominal particle sets (edge at edge_level).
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
        let hint = if results.iter().any(|r| r.composite > 0) {
            "; the image is a composite figure with several panels: split it into panels (app: Split panels; or crop each panel) and measure each micrograph"
        } else {
            ""
        };
        return Err(format!(
            "only {n} measurable particles found; check polarity, pixel size or min area{hint}"
        ));
    }
    let gap = size_gap(&flat).filter(|g| {
        let total: f64 = flat.iter().sum();
        let high: f64 = flat.iter().filter(|&&d| d >= g.2).sum();
        let share = high / total;
        g.0 >= MIXED_SIZE_GAP && (MIXED_SIZE_SHARE..=1.0 - MIXED_SIZE_SHARE).contains(&share)
    });
    let nominal_summary = stats::summarize(&flat);
    // Plain mean of the kept particles, then the border-exclusion correction.
    let m_raw = nominal_summary.mean;
    let (border_delta, u_border) = budget::border(&results, p, m_raw);
    let m = m_raw + border_delta;

    let samp = crate::prof::time("budget: sampling", || budget::sampling(&groups, p));
    let cluster = samp.cluster;
    let edge = crate::prof::time("budget: edge", || budget::edge(&results, p));
    let (u_def, m_feret) = budget::definition(&results, p, m_raw);
    let bl = budget::blur(&results, p);
    let u_touch = budget::touching(&results, p);
    let u_split = crate::prof::time("budget: splitting", || budget::splitting(&results, p));
    let small = if !external && p.small_object_check {
        crate::prof::time("budget: small_faint", || budget::small_faint(&results, p))
    } else {
        None
    };
    // Size-selective capture (spike-in recovery), own segmentation only.
    let sel = if p.selection_test && !external && p.spike_rounds > 0 && p.spikes_per_image > 0 {
        crate::prof::time("selection_test (total)", || {
            selection_test(&results, p, &flat)
        })
    } else {
        None
    };
    let (u_cal, cal_rel, max_disc) = budget::calibration(&results, p, m);

    let term = |source, kind, u, basis: String| Term {
        source,
        kind,
        u,
        basis,
    };
    let mut terms: Vec<Term> = vec![
        term(
            "sampling",
            "A",
            samp.u,
            if cluster {
                format!(
                    "cluster bootstrap over {n_img} images ({} replicates)",
                    samp.reps.len()
                )
            } else {
                format!(
                    "particle bootstrap ({} replicates); between-image variability NOT assessed",
                    samp.reps.len()
                )
            },
        ),
        term(
            "edge_criterion",
            "B",
            edge.u,
            if edge.ok {
                format!(
                    "local edge threshold swept from {:.0} % to {:.0} % ({} paired particles); spread of edge-model diameters; rectangular",
                    100.0 * (p.edge_level - p.edge_range),
                    100.0 * (p.edge_level + p.edge_range),
                    edge.n_paired
                )
            } else {
                "NOT EVALUATED: fewer than 2 particles could be measured at every edge fraction"
                    .to_string()
            },
        ),
        term(
            "calibration",
            "B",
            u_cal,
            format!("relative pixel-size uncertainty {:.2} %", 100.0 * cal_rel),
        ),
    ];
    if p.edge_level_u > 0.0 {
        terms.push(term(
            "edge_definition",
            "B",
            edge.u_definition,
            format!(
                "edge level {:.2} with standard uncertainty {:.2} (consistency of the reference edge, e.g. manual tracing): mean ECD {:.3} nm at {:.2}, {:.3} nm at {:.2}; half-difference, normal",
                p.edge_level,
                p.edge_level_u,
                edge.definition_means.0,
                p.edge_level - p.edge_level_u,
                edge.definition_means.1,
                p.edge_level + p.edge_level_u
            ),
        ));
    }
    if p.blur_correction {
        terms.push(term(
            "blur_correction",
            "B",
            bl.u,
            if bl.sigma_median_px.is_finite() {
                format!(
                    "mean correction +{:.3} nm (sigma^2/R, effective blur sigma {:.2} px); ±50 % rectangular",
                    bl.mean_corr_nm, bl.sigma_median_px
                )
            } else {
                "no particle with a measurable blur; no correction applied".to_string()
            },
        ));
    }
    if !external && p.split_touching && p.neck_range > 0.0 {
        terms.push(term(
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
    if external && !p.masks_alt.is_empty() {
        terms.push(term(
            "particle_splitting",
            "B",
            u_split,
            format!(
                "mean ECD with the external segmentation ({}) at its nominal and {} alternative setting(s); rectangular",
                p.masks_source.as_deref().unwrap_or("external tool"),
                p.masks_alt.len()
            ),
        ));
    }
    if external && p.masks_u > 0.0 {
        terms.push(term(
            "segmentation",
            "B",
            p.masks_u * m,
            format!(
                "external segmentation ({}) vs expert annotation: relative standard uncertainty {:.1} % from validation of that segmentation (scatter not explained by the other terms); normal",
                p.masks_source.as_deref().unwrap_or("external tool"),
                100.0 * p.masks_u
            ),
        ));
    }
    if let Some(s) = &sel {
        terms.push(term(
            "selection_bias",
            "B",
            s.u,
            format!(
                "spike-in recovery ({} spikes): raw mean {m_raw:.2} nm vs capture-weighted mean {:.2} nm (1/p, p >= {}); bias not corrected; rectangular",
                s.n_spikes, s.corrected, crate::selection::P_FLOOR
            ),
        ));
    }
    if !external && p.segmentation_u > 0.0 {
        // The support-film analysis has its own validation value.
        let support_mode = support_means.is_some();
        let su = if support_mode {
            p.segmentation_u.max(SUPPORT_SEGMENTATION_U)
        } else {
            p.segmentation_u
        };
        terms.push(term(
            "segmentation",
            "B",
            su * m,
            if support_mode {
                format!(
                    "support-film segmentation vs expert annotation: relative standard uncertainty {:.1} % from method validation of the support-film analysis (scatter not explained by the other terms); normal",
                    100.0 * su
                )
            } else {
                format!(
                    "own segmentation vs expert annotation: relative standard uncertainty {:.1} % from method validation (scatter not explained by the other terms); normal",
                    100.0 * su
                )
            },
        ));
    }
    if let Some((lo, hi)) = support_means {
        let k = p.support_k;
        terms.push(term(
            "support_threshold",
            "B",
            (hi - lo).abs() / 2.0 / 3f64.sqrt(),
            format!(
                "support-film detection threshold at {:.0} / {k:.0} / {:.0} robust SD of the support: mean {lo:.3} / {m_raw:.3} / {hi:.3} nm; difference as half-width, rectangular",
                k - 1.0,
                k + 1.0
            ),
        ));
    }
    if let Some(s) = &small {
        terms.push(term(
            "small_faint_objects",
            "B",
            s.u,
            format!(
                "{} of {} measured objects (in {} image(s)) form a separate small, low-contrast group: mean {m_raw:.3} nm with them, {:.3} nm without; difference as half-width, rectangular",
                s.n_faint, s.n_all, s.n_images, s.mean_without
            ),
        ));
    }
    if !external {
        terms.push(term(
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
        terms.push(term(
            "diameter_definition",
            "B",
            u_def,
            format!("ECD {m_raw:.3} nm vs mean Feret {m_feret:.3} nm; rectangular"),
        ));
    }
    if p.border_correction {
        terms.push(term(
            "border_exclusion",
            "B",
            u_border,
            format!(
                "Miles–Lantuéjoul correction for particles dropped at the image border: {border_delta:+.3} nm applied (plain mean {m_raw:.3} nm); ±50 % rectangular"
            ),
        ));
    }
    // Reasons why the budget is incomplete (the result is then not certified).
    let mut incomplete: Vec<String> = Vec::new();
    if !edge.ok {
        incomplete.push("edge-criterion term could not be evaluated (no particle measurable across the whole edge sweep; particles too small or contours leaking)".into());
    }
    for t in &terms {
        if !(t.u.is_finite() && t.u >= 0.0) {
            incomplete.push(format!("{} term is not a finite number", t.source));
        }
    }
    if !(m.is_finite() && m > 0.0) {
        return Err(format!(
            "mean diameter is not a positive finite number ({m})"
        ));
    }
    for t in terms.iter_mut() {
        if !t.u.is_finite() {
            t.u = 0.0;
        }
    }
    let comb = budget::combine(&terms, samp.u, samp.nu);
    let (uc, nu_eff, dominant) = (comb.uc, comb.nu_eff, comb.dominant);
    // Monte Carlo check of the GUM framework; if mean ± U does not contain
    // the Monte Carlo 95 % interval, U is enlarged to contain it.
    let rep_mean = stats::mean(&samp.reps.iter().map(|s| s.mean).collect::<Vec<_>>());
    let devs: Vec<f64> = samp.reps.iter().map(|s| s.mean - rep_mean).collect();
    let mc = budget::monte_carlo(&terms, &devs, m, comb.big_u, p.seed, MC_DRAWS);
    let big_u = if mc.covered { comb.big_u } else { mc.u_needed };
    let k_cov = if uc > 0.0 { big_u / uc } else { comb.k };
    let u_samp = samp.u;
    let reps = &samp.reps;
    let budget: Vec<Value> = terms
        .iter()
        .map(|t| {
            json!({"source": t.source, "type": t.kind, "u_nm": t.u,
                   "contribution_percent": if uc > 0.0 { 100.0 * t.u * t.u / (uc * uc) } else { 0.0 },
                   "basis": t.basis})
        })
        .collect();

    // Recommendation for the sampling term.
    let ratio = (u_samp / (p.target_rel * m)).powi(2);
    let n_req = (n as f64 * ratio).ceil() as usize;
    let img_req = (n_img as f64 * ratio).ceil() as usize;

    let zone = if p.zone_check && !p.full_image {
        crate::prof::time("zone check", || {
            zone_check(&paths, &results, &groups, p, big_u)
        })
    } else {
        None
    };

    // Warnings.
    let mut warnings = Vec::new();
    if let Some(w) = zone.as_ref().and_then(|z| z["warning"].as_str()) {
        warnings.push(w.to_string());
    }
    if let Some(n) = &auto_note {
        warnings.push(n.clone());
    }
    if external && p.masks_alt.is_empty() {
        warnings.push("external segmentation used: separation of touching particles is the responsibility of that tool and is not in the budget".to_string());
    }
    if external && p.masks_u == 0.0 {
        warnings.push("external segmentation used without a stated uncertainty (masks_u = 0): its scatter against expert annotation is not in the budget".to_string());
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
    // Share of the measurable foreground area left unmeasured in aggregates.
    let (agg_area, inc_area) =
        all_nominal
            .iter()
            .filter(|q| !q.touches_edge)
            .fold((0usize, 0usize), |(a, i), q| {
                if q.solidity < p.aggregate_solidity {
                    (a + q.area_px, i)
                } else if q.rel_size >= p.fragment_ratio {
                    (a, i + q.area_px)
                } else {
                    (a, i)
                }
            });
    let agg_area_frac = agg_area as f64 / (agg_area + inc_area).max(1) as f64;
    if agg_frac > 0.10 {
        warnings.push(format!(
            "{:.0} % of objects were excluded as aggregates/touching particles; the result may be biased towards isolated particles",
            100.0 * agg_frac
        ));
    }
    let n_undet: usize = results.iter().map(|r| r.n_undetectable).sum();
    let n_texture: usize = results.iter().map(|r| r.n_texture).sum();
    let n_ignored: usize = results.iter().map(|r| r.n_ignored).sum();
    if n_texture > 0 {
        let (cut, d) = results
            .iter()
            .filter_map(|r| r.texture_split)
            .fold((f64::NAN, f64::INFINITY), |(c, dd), (c2, d2)| {
                (if c.is_nan() { c2 } else { c.max(c2) }, dd.min(d2))
            });
        warnings.push(format!(
            "{n_texture} low-contrast objects were rejected as background texture: the object contrasts formed two separate populations (separation d' >= {d:.1}; contrast threshold up to {cut:.1} grey levels); disable with --no-texture-filter if the faint objects are particles"
        ));
    }
    if let Some(s) = &small {
        warnings.push(format!(
            "{} of the {} measured objects form a separate group of small, low-contrast objects (in {} image(s)); they may be small particles or debris/texture that would not be counted. The mean includes them; without them it would be {:.2} nm. The difference is in the uncertainty budget (small_faint_objects); check the overlay, and use --masks to decide which objects are particles",
            s.n_faint, s.n_all, s.n_images, s.mean_without
        ));
    }
    if n_undet > 0 {
        warnings.push(format!(
            "{n_undet} detected objects were rejected as not distinguishable from background noise or texture (Rose criterion: contrast / noise x sqrt(area) < {})",
            crate::local::ROSE_K
        ));
    }
    // A mat of fibres or wires left in unresolved aggregates: say so and
    // point to the fibre mode instead of advice for crowded particles.
    let fibre_cover = if agg_area_frac > MAX_UNRESOLVED_AREA_FRACTION {
        results
            .iter()
            .map(|r| crate::fibre::mat_coverage(&r.loaded.image, p.sigma, p.edge_level, r.bright))
            .fold(0.0f64, f64::max)
    } else {
        0.0
    };
    if fibre_cover >= FIBRE_HINT {
        warnings.push(format!(
            "much of the foreground looks like fibres or wires ({:.0} % covered by fibre-like pieces): if the sample is a mat of fibres or wires, particle sizes do not describe it; measure the fibre diameter instead (--fibres; app: kind of images Fibres)",
            100.0 * fibre_cover
        ));
    }
    if agg_area_frac > MAX_UNRESOLVED_AREA_FRACTION {
        warnings.push(format!(
            "{:.0} % of the detected foreground area lies in aggregates that could not be separated and measured: the measured particles may not represent the sample (often background texture or shading segmented with the particles); use --masks with a segmentation that separates them",
            100.0 * agg_area_frac
        ));
    }
    if n < MIN_CERTIFIED_PARTICLES {
        warnings.push(format!(
            "only {n} particles: at least {MIN_CERTIFIED_PARTICLES} are required for a certified result"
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
    if external && p.masks_min_px > 0.0 && med_px < p.masks_min_px {
        warnings.push(format!(
            "median particle is {med_px:.1} px across, below the {:.0} px down to which the external segmentation ({}) was validated; its size error there can exceed the stated segmentation uncertainty (Cellpose undersized such particles by 12-22 % in validation)",
            p.masks_min_px,
            p.masks_source.as_deref().unwrap_or("external tool")
        ));
    }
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
    if p.blur_correction && bl.n_uncorrected > bl.n / 10 {
        warnings.push(format!(
            "{} particles are smaller than 3x the blur (R < 3 sigma) and were not blur-corrected; their size is less reliable",
            bl.n_uncorrected
        ));
    }
    if let Some(s) = &sel {
        if s.selective {
            warnings.push(format!(
                "size-selective capture: spikes of {:.0} nm were recovered {:.1}x as often as spikes of {:.0} nm (D90 vs D10); the mean of the captured particles is biased and the result is NOT certified — trace the particles with another tool and use --masks",
                s.d90, s.ratio, s.d10
            ));
        } else if (s.ratio_ci.0 > 1.0 || s.ratio_ci.1 < 1.0)
            && s.ratio <= 1.5
            && s.ratio >= 1.0 / 1.5
        {
            warnings.push(format!(
                "moderate size-selective capture: capture ratio D90/D10 = {:.2} (95 % interval {:.2}-{:.2}) excludes 1 but is within the 1.5 certification limit; its effect on the mean is carried by the selection_bias term",
                s.ratio, s.ratio_ci.0, s.ratio_ci.1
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
    if !mc.covered {
        warnings.push(format!(
            "the GUM interval (k = {:.2}) did not contain the Monte Carlo 95 % interval; U was enlarged to {:.2} nm (k = {:.2})",
            comb.k, big_u, k_cov
        ));
    }
    for r in &incomplete {
        warnings.push(format!(
            "incomplete uncertainty budget: {r}; the result is NOT certified"
        ));
    }
    if edge.ok && 2 * edge.n_paired < n {
        warnings.push(format!(
            "the edge-criterion term rests on {} of {n} particles (the others could not be measured at every edge fraction)",
            edge.n_paired
        ));
    }
    if n_edge > 0 {
        warnings.push(format!(
            "{n_edge} particles touching the image border were excluded{}",
            if p.border_correction {
                "; the mean is corrected for this (Miles–Lantuéjoul)"
            } else {
                " (this favours small particles; border correction is off)"
            }
        ));
    }

    let inputs: Vec<Value> = results
        .iter()
        .map(|r| {
            let mut v = json!({"file": r.loaded.file_name, "sha256": r.loaded.sha256,
                   "width_px": r.loaded.image.w, "height_px_analyzed": r.loaded.image.h,
                   "pixel_size_nm": r.pixel_size_nm, "scale_source": r.scale_source, "segmentation": r.segmentation,
                   "particles_bright": r.bright, "otsu_threshold": r.otsu, "unclosed_contours": r.n_leaked,
                   "background_level": r.level_bg, "particle_level": r.level_fg,
                   "particles_included": r.nominal().filter(|q| included(q, p)).count(),
                   "notes": r.loaded.notes});
            // Only with user regions, so that other certificates keep their form.
            if let Some(reg) = &r.region {
                v["region"] = reg.clone();
            }
            if r.sigma_used != p.sigma {
                v["gaussian_sigma_px"] = json!(r.sigma_used);
            }
            v
        })
        .collect();
    let mut params = json!({
        "pixel_size_nm_override": p.pixel_size_nm, "polarity": format!("{:?}", p.polarity),
        "gaussian_sigma_px": p.sigma, "min_area_px": p.min_area_px,
        "calibration_relative_u": p.cal_rel_u, "segmentation_u": p.segmentation_u, "edge_level": p.edge_level, "edge_level_u": p.edge_level_u, "texture_filter": p.texture_filter, "small_object_check": p.small_object_check, "edge_fraction_range": p.edge_range,
        "crop_bottom_px": p.crop_bottom, "bootstrap_replicates": p.bootstrap, "seed": p.seed,
        "target_relative_sampling_u": p.target_rel, "aggregate_solidity": p.aggregate_solidity, "fragment_ratio": p.fragment_ratio,
        "include_definitional": p.include_definitional, "blur_correction": p.blur_correction, "border_correction": p.border_correction,
        "split_touching": p.split_touching, "neck_ratio": p.neck_ratio, "neck_range": p.neck_range,
        "selection_test": p.selection_test, "spike_rounds": p.spike_rounds, "spikes_per_image": p.spikes_per_image,
        "external_masks": p.masks_dir.is_some(), "external_masks_source": p.masks_source,
        "external_masks_alternatives": p.masks_alt.len(), "external_masks_u": p.masks_u, "external_masks_min_px": p.masks_min_px,
        "feret_correction_px": crate::measure::FERET_CORRECTION_PX,
        "feret_min_correction": "lattice spacing on straight hull edges",
    });
    if p.support && !p.afm && !external {
        params["support_film"] = json!(if auto_note.is_some() {
            "automatic"
        } else {
            "on"
        });
    }
    if let Some(f) = &p.regions_file {
        params["regions_file"] = json!(f.file_name().map(|s| s.to_string_lossy().into_owned()));
    }
    let too_few = n < MIN_CERTIFIED_PARTICLES;
    let n_composite = results.iter().filter(|r| r.composite > 0).count();
    let unresolved = agg_area_frac > MAX_UNRESOLVED_AREA_FRACTION;
    let selective = !unresolved && sel.as_ref().map(|s| s.selective).unwrap_or(false);
    let u_rest = k_cov
        * terms
            .iter()
            .filter(|t| t.source != "selection_bias")
            .map(|t| t.u * t.u)
            .sum::<f64>()
            .sqrt();
    let range = sel.as_ref().map(|s| {
        let c = s.corrected + border_delta;
        (m.min(c) - u_rest, m.max(c) + u_rest)
    });
    let statement = if n_composite > 0 {
        format!(
            "NOT CERTIFIED (composite figure). Mean ECD of the measured objects = {:.2} nm; {n_composite} image(s) hold several panels separated by white or black gutters, which may have different scales, plots or text; split them into panels and measure each micrograph on its own; N = {n} particles in {n_img} image(s)",
            m
        )
    } else if let Some((ratio, lo, hi, below)) = gap {
        format!(
            "NOT CERTIFIED (two size populations). Mean ECD of the measured objects = {:.2} nm; {below} object(s) up to {lo:.2} nm and {} from {hi:.2} nm, {ratio:.0} times larger (for example one large particle with small specks of dust or texture), so one mean describes neither; raise the minimum area, or select a region, so that only the particles of interest are measured; N = {n} particles in {n_img} image(s)",
            m,
            n - below
        )
    } else if unresolved {
        format!(
            "NOT CERTIFIED (mostly unresolved aggregates). Mean ECD of the measured particles = {:.2} nm; {:.0} % of the detected foreground area lies in aggregates that could not be measured, so no interval is claimed for the population; N = {n} particles in {n_img} image(s)",
            m,
            100.0 * agg_area_frac
        )
    } else if selective {
        let (lo, hi) = range.unwrap();
        format!(
            "NOT CERTIFIED (size-selective capture). Mean ECD of the captured particles = {:.2} nm; population mean estimated between {lo:.1} and {hi:.1} nm (raw and capture-weighted means ± U without the selection term); N = {n} particles in {n_img} image(s)",
            m
        )
    } else if too_few {
        format!(
            "NOT CERTIFIED (too few particles). Mean ECD = {:.2} nm; U = {:.2} nm (k = {:.2}) from only {n} particles (at least {MIN_CERTIFIED_PARTICLES} are required); N = {n} particles in {n_img} image(s)",
            m, big_u, k_cov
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
    let certified = n_composite == 0
        && gap.is_none()
        && !unresolved
        && !selective
        && !too_few
        && incomplete.is_empty();
    let mut core = json!({
        "tool": "PartiCert", "version": VERSION, "schema_version": CERTIFICATE_SCHEMA_VERSION,
        "measurand": format!(
            "{}; particle edge at {:.0} % of the local contrast",
            if p.border_correction { "number-weighted arithmetic mean equivalent circular diameter (ECD) of the isolated particles, corrected for border exclusion (Miles–Lantuéjoul)" } else { "arithmetic mean equivalent circular diameter (ECD) of isolated particles not touching the image border" },
            100.0 * p.edge_level
        ),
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
        "monte_carlo_check": {
            "method": "JCGM 101:2008 section 8: draws of the budget (bootstrap sampling deviations, normal calibration, rectangular Type B terms); probabilistically symmetric 95 % interval compared with mean ± U",
            "draws": mc.draws, "interval_95_nm": [mc.interval.0, mc.interval.1],
            "gum_interval_nm": [m - comb.big_u, m + comb.big_u], "tolerance_nm": mc.tolerance,
            "gum_validated": mc.validated, "gum_interval_covers": mc.covered,
            "expanded_uncertainty_enlarged": !mc.covered
        },
        "uncertainty_budget": budget, "dominant_source": dominant,
        "distribution_nm": {
            "nominal": summary_json(&nominal_summary),
            "ci95_mean": stats::ci95(reps, |s| s.mean),
            "ci95_median": stats::ci95(reps, |s| s.median),
            "ci95_sd": stats::ci95(reps, |s| s.sd),
            "ci95_geometric_sd": stats::ci95(reps, |s| s.gsd),
            "note": "confidence intervals reflect sampling only"
        },
        "edge_sweep": edge.sweep.iter().map(|s| json!({"edge_fraction": s.0, "n_paired_particles": s.1,
                                                        "mean_ecd_raw_nm": s.2, "mean_ecd_edge_model_nm": s.3})).collect::<Vec<_>>(),
        "recommendation": {
            "target_relative_sampling_u_percent": 100.0 * p.target_rel,
            "particles_needed": n_req,
            "images_needed": if cluster { Some(img_req) } else { None },
            "note": "assumes the same per-image particle density and variability"
        },
        "unresolved_aggregates": {"object_fraction": agg_frac, "area_fraction": agg_area_frac, "fibre_like": fibre_cover >= FIBRE_HINT, "fibre_cover": fibre_cover,
                                  "max_area_fraction": MAX_UNRESOLVED_AREA_FRACTION, "exceeded": unresolved},
        "excluded": {"touching_border": n_edge, "aggregates": n_agg, "fragments": n_frag, "undetectable": n_undet, "background_texture": n_texture},
        "resolution": {"effective_blur_sigma_px_median": bl.sigma_median_px,
                       "mean_blur_correction_nm": bl.mean_corr_nm,
                       "particles_not_blur_corrected": bl.n_uncorrected},
        "warnings": warnings,
    });
    if n_ignored > 0 {
        core["excluded"]["touching_ignored_zones"] = json!(n_ignored);
    }
    if let Some(z) = zone {
        core["zone_check"] = z;
    }
    if p.regions_file.is_some() {
        core["excluded"]["touching_ignored_zones"] = json!(n_ignored);
        core["excluded"]["removed_by_hand"] =
            json!(results.iter().map(|r| r.n_removed).sum::<usize>());
    }
    // AFM: particle heights above the substrate (calibrated height data).
    let afm_any = results.iter().any(|r| r.loaded.afm_height);
    let heights: Vec<f64> = results
        .iter()
        .filter(|r| r.loaded.afm_height)
        .flat_map(|r| r.nominal().filter(|q| included(q, p)).map(|q| q.height_nm))
        .filter(|v| v.is_finite())
        .collect();
    if afm_any {
        let nh = heights.len();
        let mh = heights.iter().sum::<f64>() / nh.max(1) as f64;
        let sd = if nh > 1 {
            (heights.iter().map(|v| (v - mh).powi(2)).sum::<f64>() / (nh - 1) as f64).sqrt()
        } else {
            f64::NAN
        };
        let mut s = heights.clone();
        s.sort_by(|a, b| a.total_cmp(b));
        let med = if nh > 0 { s[nh / 2] } else { f64::NAN };
        core["afm_height"] = json!({
            "n_particles": nh,
            "mean_height_nm": mh,
            "sd_height_nm": sd,
            "median_height_nm": med,
            "u_mean_sampling_nm": sd / (nh.max(1) as f64).sqrt(),
            "definition": "maximum height of each included particle above the median of the levelled background around it (ring of 4 px)",
            "note": "AFM lateral sizes (ECD, Feret) are widened by the tip radius; for round particles the height is usually the better diameter. The z calibration uncertainty of the scanner is not included."
        });
    }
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
        "image,label,x_px,y_px,area_px,ecd_nm,feret_max_nm,feret_min_nm,aspect_ratio,solidity,rel_size,touches_border,aggregate,fragment,included",
    );
    csv.push_str(if afm_any { ",height_nm\n" } else { "\n" });
    for r in &results {
        let s = r.pixel_size_nm;
        let fname = csv_field(&r.loaded.file_name);
        for q in r.nominal() {
            let _ = writeln!(
                csv,
                "{},{},{:.2},{:.2},{},{:.4},{:.4},{:.4},{:.4},{:.4},{:.3},{},{},{},{}{}",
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
                included(&q, p),
                if afm_any {
                    if q.height_nm.is_finite() {
                        format!(",{:.3}", q.height_nm)
                    } else {
                        ",".to_string()
                    }
                } else {
                    String::new()
                }
            );
        }
    }

    // Human-readable summary.
    let mut sum = String::new();
    let _ = writeln!(sum, "PartiCert {VERSION} — measurement certificate\n");
    let _ = writeln!(sum, "{statement}");
    if let Some(a) = certificate.get("afm_height") {
        let _ = writeln!(
            sum,
            "AFM particle height: mean {:.2} nm (SD {:.2} nm, median {:.2} nm, n = {}); lateral sizes are widened by the AFM tip.",
            a["mean_height_nm"].as_f64().unwrap_or(f64::NAN),
            a["sd_height_nm"].as_f64().unwrap_or(f64::NAN),
            a["median_height_nm"].as_f64().unwrap_or(f64::NAN),
            a["n_particles"]
        );
    }
    let _ = writeln!(
        sum,
        "Relative expanded uncertainty: {:.1} %\n",
        100.0 * big_u / m
    );
    let _ = writeln!(sum, "Uncertainty budget (standard uncertainties):");
    for t in &terms {
        let pct = if uc > 0.0 {
            100.0 * t.u * t.u / (uc * uc)
        } else {
            0.0
        };
        let _ = writeln!(
            sum,
            "  {:<20} {:>9.3} nm  {:>5.1} %   {}",
            t.source, t.u, pct, t.basis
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
    let median_snr = {
        let mut v: Vec<f64> = results.iter().map(|r| r.snr0).collect();
        v.sort_by(|a, b| a.total_cmp(b));
        v[v.len() / 2]
    };
    Ok(Analysis {
        median_snr,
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
        let table = if self.certificate["mode"] == "fibres" {
            "fibres.csv"
        } else {
            "particles.csv"
        };
        w(table, &self.particles_csv)?;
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
mod gap_tests {
    use super::*;

    #[test]
    fn size_gap_separates_two_populations() {
        let mut x: Vec<f64> = (0..30).map(|i| 5.0 + 0.4 * i as f64).collect();
        x.push(850.0);
        let (r, lo, hi, below) = size_gap(&x).unwrap();
        assert!(r > MIXED_SIZE_GAP && below == 30 && hi == 850.0 && lo < 18.0);
        let y: Vec<f64> = (0..40).map(|i| 20.0 * 1.05f64.powi(i)).collect();
        assert!(size_gap(&y).unwrap().0 < 1.1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::image::probit;

    use crate::testutil::{tmpdir, write, Scene};

    /// Two 256 x 256 scenes side by side (radii r_left, r_right), written as
    /// one TIFF, with a regions file cropping it to the left half.
    fn halves(dir: &Path, r_left: f64, r_right: f64) -> (PathBuf, PathBuf) {
        let scene = |r: f64, seed: u64| Scene {
            r,
            n: if r < 8.0 { 60 } else { 25 },
            seed,
            ..Scene::default()
        };
        let (a, _) = crate::testutil::render(&scene(r_left, 3));
        let (b, _) = crate::testutil::render(&scene(r_right, 4));
        let mut px = Vec::with_capacity(512 * 256);
        for y in 0..256 {
            px.extend_from_slice(&a[y * 256..(y + 1) * 256]);
            px.extend_from_slice(&b[y * 256..(y + 1) * 256]);
        }
        let path = dir.join("halves.tif");
        let f = std::fs::File::create(&path).unwrap();
        tiff::encoder::TiffEncoder::new(std::io::BufWriter::new(f))
            .unwrap()
            .write_image::<tiff::encoder::colortype::Gray8>(512, 256, &px)
            .unwrap();
        let reg = dir.join("regions.json");
        std::fs::write(&reg, r#"{"halves.tif": {"crop": [0, 0, 256, 256]}}"#).unwrap();
        (path, reg)
    }

    #[test]
    fn zone_check_flags_a_selective_region() {
        let d = tmpdir("zone_sel");
        let (img, reg) = halves(&d, 6.0, 12.0);
        let p = Params {
            pixel_size_nm: Some(1.0),
            regions_file: Some(reg),
            selection_test: false,
            bootstrap: 200,
            ..Params::default()
        };
        let a = analyze_paths(&[img], &p).unwrap();
        let z = &a.certificate["zone_check"];
        assert_eq!(z["verdict"], json!("selective"), "{z}");
        assert!(
            z["mean_outside_nm"].as_f64().unwrap() > 1.5 * z["mean_inside_nm"].as_f64().unwrap()
        );
        let w = a.certificate["warnings"].as_array().unwrap();
        assert!(w.iter().any(|s| s.as_str().unwrap().contains("selective")));
        // Without the check: no entry.
        let a = analyze_paths(
            &[d.join("halves.tif")],
            &Params {
                zone_check: false,
                ..p
            },
        )
        .unwrap();
        assert!(a.certificate.get("zone_check").is_none());
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn zone_check_accepts_a_representative_region() {
        let d = tmpdir("zone_ok");
        let (img, reg) = halves(&d, 9.0, 9.0);
        let p = Params {
            pixel_size_nm: Some(1.0),
            regions_file: Some(reg),
            selection_test: false,
            bootstrap: 200,
            ..Params::default()
        };
        let a = analyze_paths(&[img], &p).unwrap();
        let z = &a.certificate["zone_check"];
        assert_eq!(z["verdict"], json!("consistent"), "{z}");
        assert!(z["n_outside"].as_u64().unwrap() >= 15);
        std::fs::remove_dir_all(&d).ok();
    }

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
                edge_level: 0.02,
                ..Params::default()
            },
            Params {
                edge_level: 0.1,
                edge_range: 0.15,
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
    fn lower_edge_level_moves_the_edge_out_by_the_blur() {
        // A blurred straight edge crosses level f at sigma * probit(1 - f)
        // outside the true edge, so the 20 % contour is wider than the 50 %
        // one by 2 sigma probit(0.8) in diameter. Blur here: 3x3 box (var
        // 2/3), PartiCert's Gaussian smoothing (sigma 1), pixel (var 1/12).
        let d = tmpdir("edgelevel");
        let paths: Vec<PathBuf> = (0..3)
            .map(|i| synth(&d, &format!("s{i}.tif"), 10.0, 20, 21 + i))
            .collect();
        let run = |edge_level: f64| {
            let p = Params {
                pixel_size_nm: Some(1.0),
                bootstrap: 100,
                selection_test: false,
                edge_level,
                ..Params::default()
            };
            analyze_paths(&paths, &p).unwrap().certificate
        };
        let (c50, c20) = (run(0.5), run(0.2));
        let mean = |c: &Value| c["result"]["mean_ecd_nm"].as_f64().unwrap();
        let sigma = (2.0f64 / 3.0 + 1.0 + 1.0 / 12.0).sqrt();
        let expected = 2.0 * sigma * probit(0.8);
        let shift = mean(&c20) - mean(&c50);
        assert!(
            (shift - expected).abs() < 0.35 * expected,
            "shift {shift:.3} px, expected {expected:.3} px"
        );
        assert!(c20["measurand"].as_str().unwrap().contains("edge at 20 %"));
        assert!(c50["measurand"].as_str().unwrap().contains("edge at 50 %"));
        assert_eq!(c20["parameters"]["edge_level"], json!(0.2));
        // With an edge-level uncertainty the definitional term appears and
        // equals half the mean change over level ± u.
        let p = Params {
            pixel_size_nm: Some(1.0),
            bootstrap: 100,
            selection_test: false,
            edge_level: 0.2,
            edge_level_u: 0.1,
            ..Params::default()
        };
        let cu = analyze_paths(&paths, &p).unwrap().certificate;
        let t = cu["uncertainty_budget"]
            .as_array()
            .unwrap()
            .iter()
            .find(|t| t["source"] == "edge_definition")
            .expect("edge_definition term");
        let u = t["u_nm"].as_f64().unwrap();
        // Half of D(0.1) - D(0.3) = 2 sigma (probit(0.9) - probit(0.7)).
        let want = sigma * (probit(0.9) - probit(0.7));
        assert!(
            (u - want).abs() < 0.35 * want,
            "u {u:.3}, expected about {want:.3}"
        );
        assert!(
            cu["result"]["expanded_uncertainty_nm"].as_f64().unwrap()
                > c20["result"]["expanded_uncertainty_nm"].as_f64().unwrap()
        );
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

    #[test]
    fn mostly_unresolved_foreground_is_not_certified() {
        // 40 small particles plus one large, non-convex bright region (a
        // thick open ring, like segmented background texture) holding most
        // of the foreground area: no certificate, no population range.
        let d = tmpdir("unresolved");
        let s = crate::testutil::Scene {
            w: 384,
            h: 384,
            r: 6.0,
            n: 40,
            seed: 5,
            ..crate::testutil::Scene::default()
        };
        let (mut px, _) = crate::testutil::render(&s);
        let (cx, cy) = (192.0f64, 192.0f64);
        for y in 0..s.h {
            for x in 0..s.w {
                let (dx, dy) = (x as f64 - cx, y as f64 - cy);
                let rr = dx.hypot(dy);
                if (95.0..140.0).contains(&rr) && dx > -60.0 {
                    px[y * s.w + x] = px[y * s.w + x].max(200);
                }
            }
        }
        let path = d.join("u.tif");
        let f = std::fs::File::create(&path).unwrap();
        tiff::encoder::TiffEncoder::new(std::io::BufWriter::new(f))
            .unwrap()
            .write_image::<tiff::encoder::colortype::Gray8>(s.w as u32, s.h as u32, &px)
            .unwrap();
        let p = Params {
            pixel_size_nm: Some(1.0),
            bootstrap: 200,
            selection_test: false,
            ..Params::default()
        };
        let a = analyze_paths(&[path], &p).unwrap();
        let ua = &a.certificate["unresolved_aggregates"];
        assert!(
            ua["area_fraction"].as_f64().unwrap() > MAX_UNRESOLVED_AREA_FRACTION,
            "{ua}"
        );
        let res = &a.certificate["result"];
        assert_eq!(res["certified"], json!(false));
        assert_eq!(res["population_mean_range_nm"], Value::Null);
        assert!(res["statement"]
            .as_str()
            .unwrap()
            .starts_with("NOT CERTIFIED (mostly unresolved aggregates)"));
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn a_few_saturated_objects_do_not_hide_the_particles() {
        // Faint particles plus three saturated clusters (0.7 % of the
        // field): Otsu's threshold falls between particles and clusters.
        let d = crate::testutil::tmpdir("saturated");
        let s = crate::testutil::Scene {
            w: 512,
            h: 512,
            r: 8.0,
            n: 60,
            seed: 11,
            ..Default::default()
        };
        let (mut px, _) = crate::testutil::render(&s);
        for v in px.iter_mut() {
            *v = (40.0 + (*v as f64 - 40.0) * 0.25).max(0.0) as u8;
        }
        for (cx, cy) in [(60.0, 450.0), (450.0, 60.0), (256.0, 470.0)] {
            for y in 0..s.h {
                for x in 0..s.w {
                    if (x as f64 - cx).hypot(y as f64 - cy) <= 14.0 {
                        px[y * s.w + x] = 255;
                    }
                }
            }
        }
        let path = d.join("sat.tif");
        let f = std::fs::File::create(&path).unwrap();
        tiff::encoder::TiffEncoder::new(std::io::BufWriter::new(f))
            .unwrap()
            .write_image::<tiff::encoder::colortype::Gray8>(s.w as u32, s.h as u32, &px)
            .unwrap();
        let p = Params {
            pixel_size_nm: Some(1.0),
            bootstrap: 200,
            selection_test: false,
            ..Params::default()
        };
        let a = analyze_paths(&[path], &p).unwrap();
        let n = a.certificate["result"]["n_particles"].as_u64().unwrap();
        assert!(n >= 40, "only {n} particles");
        let notes = a.certificate["inputs"][0]["notes"].to_string();
        assert!(notes.contains("threshold re-estimated"), "{notes}");
        std::fs::remove_dir_all(&d).ok();
    }

    #[test]
    fn splitting_term_ignores_rejected_texture() {
        // Bright particles plus many faint, small blobs (background texture):
        // the texture filter rejects the blobs, and the splitting term (the
        // same analysis with a stricter and a looser neck criterion) must
        // not bring them back.
        let d = crate::testutil::tmpdir("texture_split");
        let s = crate::testutil::Scene {
            w: 512,
            h: 512,
            r: 12.0,
            spread: 0.15,
            n: 45,
            seed: 7,
            ..Default::default()
        };
        let (mut px, _) = crate::testutil::render(&s);
        let mut rng = crate::stats::Rng::new(99);
        let (mut placed, mut tries) = (0, 0);
        while placed < 700 && tries < 200_000 {
            tries += 1;
            let (cx, cy) = (
                4.0 + crate::testutil::unif(&mut rng) * 504.0,
                4.0 + crate::testutil::unif(&mut rng) * 504.0,
            );
            let r = 3.0 + 2.0 * crate::testutil::unif(&mut rng);
            let (x0, y0) = ((cx - r - 1.0) as usize, (cy - r - 1.0) as usize);
            let free = (y0..(cy + r + 2.0) as usize).all(|y| {
                (x0..(cx + r + 2.0) as usize).all(|x| x < 512 && y < 512 && px[y * 512 + x] < 60)
            });
            if !free {
                continue;
            }
            for y in y0..(cy + r + 2.0) as usize {
                for x in x0..(cx + r + 2.0) as usize {
                    if (x as f64 - cx).hypot(y as f64 - cy) <= r {
                        px[y * 512 + x] = px[y * 512 + x].saturating_add(65);
                    }
                }
            }
            placed += 1;
        }
        let path = d.join("tex.tif");
        let f = std::fs::File::create(&path).unwrap();
        tiff::encoder::TiffEncoder::new(std::io::BufWriter::new(f))
            .unwrap()
            .write_image::<tiff::encoder::colortype::Gray8>(512, 512, &px)
            .unwrap();
        let p = Params {
            pixel_size_nm: Some(1.0),
            bootstrap: 200,
            selection_test: false,
            min_area_px: 12,
            ..Params::default()
        };
        let a = analyze_paths(&[path], &p).unwrap();
        let c = &a.certificate;
        let n_tex = c["excluded"]["background_texture"].as_u64().unwrap();
        assert!(
            n_tex >= 100,
            "texture filter rejected only {n_tex} objects
{}",
            a.summary
        );
        let mean = c["result"]["mean_ecd_nm"].as_f64().unwrap();
        let u_split = c["uncertainty_budget"]
            .as_array()
            .unwrap()
            .iter()
            .find(|t| t["source"] == "particle_splitting")
            .map(|t| t["u_nm"].as_f64().unwrap())
            .unwrap_or(0.0);
        assert!(
            u_split < 0.01 * mean,
            "splitting term {u_split:.3} nm on mean {mean:.2} nm"
        );
        std::fs::remove_dir_all(&d).ok();
    }
}
