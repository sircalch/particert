//! Fibre mode certificate: mean fibre diameter with its uncertainty budget.

use crate::analysis::{Analysis, CERTIFICATE_SCHEMA_VERSION, VERSION};
use crate::budget::{self, Term};
use crate::fibre::{blur_sigma, deblur_width, deblur_width_at, Fibre};
use crate::image::ImageResult;
use crate::params::Params;
use crate::stats::{self, SQRT3};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::fmt::Write as _;

/// Fewer measured fibre pieces than this: not certified.
pub const MIN_CERTIFIED_FIBRES: usize = 30;
/// Median fibre narrower than this many px: not certified (the width is
/// mostly pixel grid and blur).
pub const MIN_FIBRE_PX: f64 = 3.0;
/// Below this median width the result is flagged (use more magnification).
pub const WARN_FIBRE_PX: f64 = 6.0;
/// Measured fibre pieces covering less than this share of the fibre-coloured
/// area: not certified. The image is then mostly something else (bundles
/// or films wider than the fibres, particles, background texture): fibre
/// mats on the web and the thesis image tried cover 0.05-0.14, a bundle of
/// unresolved silver nanowires 0.019 (its pieces were background texture).
pub const MIN_FIBRE_COVER: f64 = 0.03;

struct Row<'a> {
    img: usize,
    f: &'a Fibre,
    px: f64,
    /// Blur-corrected 50 % width (px); None when not above the blur width.
    d: Option<f64>,
    sigma: Option<f64>,
    /// Far wider than the rest (Tukey's upper fence): two fibres side by
    /// side measured as one.
    pair: bool,
}

/// Pieces wider than Q3 + PAIR_FENCE x IQR of the corrected diameters are
/// taken as two fibres side by side.
pub const PAIR_FENCE: f64 = 1.5;

pub(crate) fn certificate(results: Vec<ImageResult>, p: &Params) -> Analysis {
    let n_img = results.len();
    let mut rows: Vec<Row> = Vec::new();
    let mut sigmas: Vec<Option<f64>> = Vec::new();
    for (k, r) in results.iter().enumerate() {
        let fi = r.fibres.as_ref().expect("fibre mode");
        let s = if p.blur_correction {
            blur_sigma(&fi.fibres.iter().collect::<Vec<_>>())
        } else {
            None
        };
        sigmas.push(s);
        for f in &fi.fibres {
            let d = match s {
                Some(s) => deblur_width(f.widths[0], s),
                None => Some(f.widths[0]),
            };
            rows.push(Row {
                img: k,
                f,
                px: r.pixel_size_nm,
                d,
                sigma: s,
                pair: false,
            });
        }
    }
    let n_thin = rows.iter().filter(|r| r.d.is_none()).count();
    // Two fibres side by side: far above the others (upper Tukey fence).
    let mut dn: Vec<f64> = rows.iter().filter_map(|r| r.d.map(|d| d * r.px)).collect();
    dn.sort_by(f64::total_cmp);
    let mean_with_pairs = if dn.is_empty() {
        f64::NAN
    } else {
        stats::mean(&dn)
    };
    if dn.len() >= 8 {
        let q = |f: f64| dn[((dn.len() - 1) as f64 * f).round() as usize];
        let fence = q(0.75) + PAIR_FENCE * (q(0.75) - q(0.25));
        for r in rows.iter_mut() {
            r.pair = r.d.is_some_and(|d| d * r.px > fence);
        }
    }
    let n_pairs = rows.iter().filter(|r| r.pair).count();
    let used: Vec<&Row> = rows.iter().filter(|r| r.d.is_some() && !r.pair).collect();
    let n = used.len();
    let groups: Vec<Vec<f64>> = (0..n_img)
        .map(|k| {
            used.iter()
                .filter(|r| r.img == k)
                .map(|r| r.d.unwrap() * r.px)
                .collect()
        })
        .collect();
    let all: Vec<f64> = groups.iter().flatten().copied().collect();
    let m = if n > 0 { stats::mean(&all) } else { f64::NAN };
    let summ = stats::summarize(&all);
    let cluster = groups.iter().filter(|g| !g.is_empty()).count() >= 3;
    let reps = if n >= 2 {
        stats::bootstrap(&groups, cluster, p.bootstrap, p.seed)
    } else {
        Vec::new()
    };
    let u_s = if reps.is_empty() {
        f64::NAN
    } else {
        stats::sd_of(&reps, |s| s.mean)
    };
    let nu = if cluster {
        (groups.iter().filter(|g| !g.is_empty()).count() - 1) as f64
    } else {
        n.saturating_sub(1).max(1) as f64
    };
    let (u_cal, cal_rel, max_disc) = budget::calibration(&results, p, m);
    let mean_of = |g: &dyn Fn(&Row) -> f64| {
        if n == 0 {
            return f64::NAN;
        }
        used.iter().map(|r| g(r)).sum::<f64>() / n as f64
    };
    // Edge definition: the blur-corrected width at the lowest and highest
    // edge fraction (what remains is the edge's departure from a blurred
    // step).
    let (f_lo, f_hi) = (p.edge_level - p.edge_range, p.edge_level + p.edge_range);
    let at = |w: f64, s: Option<f64>, f: f64| match s {
        Some(s) => deblur_width_at(w, s, f).unwrap_or(0.0),
        None => w,
    };
    let lo = mean_of(&|r| at(r.f.widths[1], r.sigma, f_lo) * r.px);
    let hi = mean_of(&|r| at(r.f.widths[2], r.sigma, f_hi) * r.px);
    let u_edge = (lo - hi).abs() / (2.0 * SQRT3);
    // Side-by-side fibres left out: the mean lies between the means with and
    // without them.
    let u_pair = (mean_with_pairs - m).abs() / SQRT3;
    // Blur correction: applied, with half of it as a rectangular half-width.
    let corr = mean_of(&|r| (r.f.widths[0] - r.d.unwrap()) * r.px);
    let u_blur = corr.abs() / (2.0 * SQRT3);
    let term = |source, kind, u, basis: String| Term {
        source,
        kind,
        u,
        basis,
    };
    let mut terms = vec![
        term("sampling", "A", u_s, format!(
            "bootstrap of the mean over {} ({} replicates)",
            if cluster { "images (between-field variability)" } else { "fibre pieces" },
            reps.len()
        )),
        term("calibration", "B", u_cal, format!(
            "relative pixel-size uncertainty {:.2} %{}",
            100.0 * cal_rel,
            if max_disc > p.cal_rel_u * SQRT3 { " (enlarged: user value differs from metadata)" } else { "" }
        )),
        term("edge_definition", "B", u_edge, format!(
            "edge at {:.0}-{:.0} % of the local contrast instead of {:.0} % (each corrected for the blur): mean diameter {:.2} to {:.2} nm",
            100.0 * f_lo, 100.0 * f_hi, 100.0 * p.edge_level, hi, lo
        )),
        term("side_by_side_fibres", "B", if n_pairs > 0 { u_pair } else { 0.0 }, format!(
            "{n_pairs} piece(s) far wider than the rest (above Q3 + {PAIR_FENCE} IQR) taken as two fibres side by side and left out; with them the mean would be {mean_with_pairs:.2} nm"
        )),
    ];
    if p.blur_correction {
        terms.push(term("blur_correction", "B", u_blur, format!(
            "thin fibres widened by the blur (box-Gaussian model; sigma from the 25-75 % edge width relative to the 50 % width of the fibre pieces): mean correction {:.2} nm, half of it as the uncertainty",
            corr
        )));
    }
    let terms: Vec<Term> = terms
        .into_iter()
        .filter(|t| t.u.is_finite() && (t.u > 0.0 || t.source != "side_by_side_fibres"))
        .collect();
    let comb = budget::combine(&terms, if u_s.is_finite() { u_s } else { 0.0 }, nu);
    let (uc, k_cov, big_u) = (comb.uc, comb.k, comb.big_u);
    let med_px = {
        let mut v: Vec<f64> = used.iter().map(|r| r.f.widths[0]).collect();
        if v.is_empty() {
            f64::NAN
        } else {
            let k = v.len() / 2;
            *v.select_nth_unstable_by(k, f64::total_cmp).1
        }
    };
    let composite: usize = results.iter().map(|r| r.composite).sum();
    // Share of the fibre-coloured area covered by the measured pieces.
    let fibre_cover = {
        let fg: f64 = results
            .iter()
            .filter_map(|r| {
                r.fibres
                    .as_ref()
                    .map(|f| f.fg_fraction * (r.loaded.image.w * r.loaded.image.h) as f64)
            })
            .sum();
        let pieces: f64 = used
            .iter()
            .map(|r| r.f.length_px as f64 * r.f.widths[0])
            .sum();
        if fg > 0.0 {
            pieces / fg
        } else {
            0.0
        }
    };
    let sparse = n > 0 && fibre_cover < MIN_FIBRE_COVER;
    let too_few = n < MIN_CERTIFIED_FIBRES;
    let too_thin = !(med_px >= MIN_FIBRE_PX);
    let certified = !too_few && !too_thin && !sparse && composite == 0;
    let statement = if n == 0 {
        "NOT CERTIFIED (no fibres measured): no fibre piece had enough clear cross profiles"
            .to_string()
    } else if composite > 0 {
        format!("NOT CERTIFIED (composite figure). Mean fibre diameter of the measured pieces = {m:.1} nm; N = {n} fibre pieces in {n_img} image(s)")
    } else if sparse {
        format!("NOT CERTIFIED (few fibres found): the measured fibre pieces cover only {:.1} % of the fibre-coloured area, so the image is mostly not separate fibres (bundles or films wider than the fibres, particles or background texture). Mean fibre diameter of the measured pieces = {m:.1} nm; N = {n} fibre pieces in {n_img} image(s)", 100.0 * fibre_cover)
    } else if too_thin {
        format!("NOT CERTIFIED (fibres too thin in the image: median {med_px:.1} px). Mean fibre diameter of the measured pieces = {m:.1} nm; N = {n} fibre pieces in {n_img} image(s)")
    } else if too_few {
        format!("NOT CERTIFIED (too few fibres). Mean fibre diameter = {m:.1} nm; U = {big_u:.1} nm (k = {k_cov:.2}) from only {n} fibre pieces (at least {MIN_CERTIFIED_FIBRES} are required); N = {n} fibre pieces in {n_img} image(s)")
    } else {
        format!("Mean fibre diameter = {m:.1} nm ± {big_u:.1} nm (U, k = {k_cov:.2}, approx. 95 % coverage); N = {n} fibre pieces in {n_img} image(s)")
    };
    let mut warnings: Vec<String> = Vec::new();
    if n > 0 && n < 100 {
        warnings.push(format!("only {n} fibre pieces measured; 100 or more are commonly reported for fibre diameter distributions"));
    }
    if n_img < 3 {
        warnings.push("fewer than 3 images: between-image (field-of-view) variability is not included in the sampling term".to_string());
    }
    if med_px < WARN_FIBRE_PX {
        warnings.push(format!("median fibre is only {med_px:.1} px wide; pixel grid and blur dominate its edges: use higher magnification"));
    }
    if n_thin > 0 {
        warnings.push(format!("{n_thin} fibre piece(s) not wider than the blur itself were left out: their diameter cannot be measured at this magnification, so the mean is biased towards thicker fibres"));
    }
    if p.blur_correction && sigmas.iter().any(|s| s.is_none()) {
        warnings.push("blur not estimated in some images (fewer than 5 fibre pieces with a usable edge profile): thin fibres there are not corrected and may be overstated".to_string());
    }
    let (segs, rej): (usize, usize) = results
        .iter()
        .filter_map(|r| r.fibres.as_ref())
        .fold((0, 0), |a, f| (a.0 + f.n_segments, a.1 + f.n_rejected));
    if segs > 0 && rej as f64 > 0.5 * segs as f64 {
        warnings.push(format!("{rej} of {segs} fibre pieces had too few clear cross profiles (crossings, fibres lying on each other, out of focus) and were not measured"));
    }
    if composite > 0 {
        warnings.push("composite figure: several panels that may have different scales; split it before measuring".to_string());
    }
    if results
        .iter()
        .any(|r| r.scale_source.contains("no metadata found"))
    {
        warnings
            .push("pixel size supplied by the user without metadata to cross-check it".to_string());
    }
    let inputs: Vec<Value> = results
        .iter()
        .zip(&sigmas)
        .map(|(r, s)| {
            let f = r.fibres.as_ref().unwrap();
            let mut v = json!({"file": r.loaded.file_name, "sha256": r.loaded.sha256,
                "width_px": r.loaded.image.w, "height_px_analyzed": r.loaded.image.h,
                "pixel_size_nm": r.pixel_size_nm, "scale_source": r.scale_source,
                "segmentation": r.segmentation, "fibres_bright": f.bright, "otsu_threshold": f.otsu,
                "foreground_fraction": f.fg_fraction, "centreline_px": f.centreline_px,
                "fibre_pieces": f.n_segments, "fibre_pieces_not_measured": f.n_rejected,
                "blur_sigma_px": s, "notes": r.loaded.notes});
            if let Some(reg) = &r.region {
                v["region"] = reg.clone();
            }
            v
        })
        .collect();
    let budget_json: Vec<Value> = terms
        .iter()
        .map(|t| {
            json!({"source": t.source, "type": t.kind, "u_nm": t.u,
            "contribution_percent": if uc > 0.0 { 100.0 * t.u * t.u / (uc * uc) } else { 0.0 },
            "basis": t.basis})
        })
        .collect();
    let mut certificate = json!({
        "tool": "PartiCert", "version": VERSION, "schema_version": CERTIFICATE_SCHEMA_VERSION,
        "mode": "fibres",
        "measurand": format!(
            "number-weighted arithmetic mean diameter of the fibre pieces between crossings: width across the fibre where its profile is at {:.0} % of the local contrast, median along each piece, corrected for blur",
            100.0 * p.edge_level),
        "inputs": inputs,
        "parameters": {"edge_level": p.edge_level, "edge_fraction_range": p.edge_range, "smoothing_sigma_px": p.sigma,
            "calibration_relative_u": p.cal_rel_u, "blur_correction": p.blur_correction, "bootstrap": p.bootstrap, "seed": p.seed,
            "min_profiles_per_fibre": crate::fibre::MIN_PROFILES, "min_side_contrast": crate::fibre::MIN_SIDE_CONTRAST,
            "min_side_ratio": crate::fibre::MIN_SIDE_RATIO},
        "result": {"mean_diameter_nm": m, "combined_standard_uncertainty_nm": uc,
            "expanded_uncertainty_nm": big_u, "coverage_factor": k_cov,
            "effective_degrees_of_freedom": if comb.nu_eff.is_finite() && comb.nu_eff < 1e9 { json!(comb.nu_eff) } else { Value::Null },
            "relative_expanded_uncertainty_percent": 100.0 * big_u / m,
            "n_fibres": n, "n_images": n_img, "median_width_px": med_px, "fibre_cover": fibre_cover, "certified": certified,
            "statement": statement},
        "uncertainty_budget": budget_json, "dominant_source": comb.dominant,
        "distribution_nm": {"mean": summ.mean, "sd": summ.sd, "median": summ.median, "d10": summ.d10, "d90": summ.d90,
            "ci95_mean": if reps.is_empty() { Value::Null } else { json!(stats::ci95(&reps, |s| s.mean)) }},
        "excluded": {"thinner_than_blur": n_thin, "too_few_profiles": rej, "side_by_side": n_pairs},
        "warnings": warnings,
    });
    let canonical = serde_json::to_string(&certificate).unwrap_or_default();
    let result_hash = format!("{:x}", Sha256::digest(canonical.as_bytes()));
    certificate["result_hash"] = json!(result_hash);
    certificate["generated_unix_time"] = json!(std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0));
    let mut csv = String::from("image,fibre,x_px,y_px,length_px,n_profiles,width_px,diameter_nm,diameter_low_edge_nm,diameter_high_edge_nm,blur_correction_nm,excluded,included\n");
    for (i, r) in rows.iter().enumerate() {
        let name = &results[r.img].loaded.file_name;
        let name = if name.contains([',', '"']) {
            format!("\"{}\"", name.replace('"', "\"\""))
        } else {
            name.clone()
        };
        let _ = writeln!(
            csv,
            "{name},{},{:.1},{:.1},{},{},{:.3},{},{:.3},{:.3},{},{},{}",
            i + 1,
            r.f.cx,
            r.f.cy,
            r.f.length_px,
            r.f.n_profiles,
            r.f.widths[0],
            r.d.map_or(String::new(), |d| format!("{:.3}", d * r.px)),
            r.f.widths[1] * r.px,
            r.f.widths[2] * r.px,
            r.d.map_or(String::new(), |d| format!(
                "{:.3}",
                (r.f.widths[0] - d) * r.px
            )),
            if r.d.is_none() {
                "thinner_than_blur"
            } else if r.pair {
                "side_by_side"
            } else {
                ""
            },
            r.d.is_some() && !r.pair
        );
    }
    let mut summary = String::new();
    let _ = writeln!(summary, "PartiCert {VERSION} - fibre mode");
    let _ = writeln!(summary, "{statement}");
    if n > 0 {
        let _ = writeln!(
            summary,
            "Diameter distribution: median {:.1} nm, SD {:.1} nm, D10 {:.1} nm, D90 {:.1} nm",
            summ.median, summ.sd, summ.d10, summ.d90
        );
    }
    for t in &terms {
        let _ = writeln!(
            summary,
            "  {:<16} u = {:.2} nm  ({})",
            t.source, t.u, t.basis
        );
    }
    for w in certificate["warnings"].as_array().unwrap() {
        let _ = writeln!(summary, "WARNING: {}", w.as_str().unwrap_or_default());
    }
    let label_images = if p.save_masks {
        results
            .iter()
            .map(|r| {
                let f = r.fibres.as_ref().unwrap();
                let stem = std::path::Path::new(&r.loaded.file_name)
                    .file_stem()
                    .map(|s| s.to_string_lossy().into_owned())
                    .unwrap_or_default();
                (
                    stem,
                    r.loaded.image.w,
                    r.loaded.image.h,
                    f.centreline.iter().map(|&b| b as u16).collect(),
                )
            })
            .collect()
    } else {
        Vec::new()
    };
    let _ = writeln!(
        summary,
        "
result_hash: {result_hash}"
    );
    Analysis {
        label_images,
        certificate,
        particles_csv: csv,
        summary,
        median_snr: f64::NAN,
    }
}

#[cfg(test)]
mod tests {
    use crate::analysis::{analyze_paths, Params};

    #[test]
    fn fibre_mode_end_to_end() {
        // A grid of anti-aliased bright bars 7 px wide on a dark background,
        // with a light blur: diameter 7 px x 2 nm.
        let (w, h) = (360usize, 360usize);
        let mut img = vec![0u8; w * h];
        for y in 0..h {
            for x in 0..w {
                let mut cov = 0.0;
                for s in 0..16 {
                    let (px, py) = (
                        x as f64 + (s % 4) as f64 / 4.0 + 0.125 - 0.5,
                        y as f64 + (s / 4) as f64 / 4.0 + 0.125 - 0.5,
                    );
                    // Bars tilted a little, every 40 px, both directions.
                    let a = (py - 0.08 * px).rem_euclid(40.0);
                    let b = (px + 0.05 * py).rem_euclid(40.0);
                    if (a - 20.0).abs() <= 3.5 || (b - 20.0).abs() <= 3.5 {
                        cov += 1.0;
                    }
                }
                img[y * w + x] = (30.0 + 170.0 * cov / 16.0) as u8;
            }
        }
        let d = std::env::temp_dir().join(format!("particert_fibre_{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let f = d.join("bars.png");
        image::GrayImage::from_raw(w as u32, h as u32, img)
            .unwrap()
            .save(&f)
            .unwrap();
        let p = Params {
            pixel_size_nm: Some(2.0),
            fibres: true,
            bootstrap: 200,
            ..Params::default()
        };
        let a = analyze_paths(&[f], &p).unwrap();
        let r = &a.certificate["result"];
        let m = r["mean_diameter_nm"].as_f64().unwrap();
        let n = r["n_fibres"].as_u64().unwrap();
        assert_eq!(a.certificate["mode"], "fibres");
        assert!(n >= 30, "{n} pieces: {}", r["statement"]);
        assert!((m - 14.0).abs() < 0.6, "mean {m}: {}", a.summary);
        assert!(r["certified"].as_bool().unwrap(), "{}", r["statement"]);
        assert!(a.particles_csv.starts_with("image,fibre,"));
        std::fs::remove_dir_all(&d).ok();
    }
}
