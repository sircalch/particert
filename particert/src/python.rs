use crate::analysis::{analyze_paths, Params, Polarity};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::path::PathBuf;

#[pyfunction]
#[pyo3(signature = (paths, out_dir=None, pixel_size_nm=None, polarity="auto", sigma=None,
                    min_area_px=20, cal_rel_u=0.02, segmentation_u=0.04, edge_level=0.5, edge_range=0.15, edge_level_u=0.0, texture_filter=true, small_object_check=true, crop_bottom=0,
                    bootstrap=2000, seed=42, target_rel=0.01, aggregate_solidity=0.95, fragment_ratio=0.15,
                    include_definitional=true, blur_correction=true, border_correction=true,
                    split_touching=true, neck_ratio=0.85, neck_range=0.10, save_masks=false,
                    masks_dir=None, masks_alt=Vec::new(), masks_u=0.0, masks_source=None, masks_min_px=0.0, regions_file=None, afm=false, support=false, auto_support=true, selection_test=true, spike_rounds=4, spikes_per_image=12, zone_check=true, fibres=false))]
#[allow(clippy::too_many_arguments)]
fn analyze(
    py: Python<'_>,
    paths: Vec<String>,
    out_dir: Option<String>,
    pixel_size_nm: Option<f64>,
    polarity: &str,
    sigma: Option<f32>,
    min_area_px: usize,
    cal_rel_u: f64,
    segmentation_u: f64,
    edge_level: f64,
    edge_range: f64,
    edge_level_u: f64,
    texture_filter: bool,
    small_object_check: bool,
    crop_bottom: usize,
    bootstrap: usize,
    seed: u64,
    target_rel: f64,
    aggregate_solidity: f64,
    fragment_ratio: f64,
    include_definitional: bool,
    blur_correction: bool,
    border_correction: bool,
    split_touching: bool,
    neck_ratio: f64,
    neck_range: f64,
    save_masks: bool,
    masks_dir: Option<String>,
    masks_alt: Vec<String>,
    masks_u: f64,
    masks_source: Option<String>,
    masks_min_px: f64,
    regions_file: Option<String>,
    afm: bool,
    support: bool,
    auto_support: bool,
    selection_test: bool,
    spike_rounds: usize,
    spikes_per_image: usize,
    zone_check: bool,
    fibres: bool,
) -> PyResult<(String, String, String)> {
    let p = Params {
        pixel_size_nm,
        polarity: Polarity::parse(polarity).map_err(PyValueError::new_err)?,
        sigma: sigma.unwrap_or(1.0),
        auto_sigma: sigma.is_none(),
        afm,
        support,
        auto_support,
        support_k: crate::support::SUPPORT_K,
        min_area_px,
        cal_rel_u,
        segmentation_u,
        edge_level,
        edge_range,
        edge_level_u,
        texture_filter,
        small_object_check,
        crop_bottom,
        bootstrap,
        seed,
        target_rel,
        aggregate_solidity,
        fragment_ratio,
        include_definitional,
        blur_correction,
        border_correction,
        split_touching,
        neck_ratio,
        neck_range,
        save_masks,
        masks_dir: masks_dir.map(PathBuf::from),
        masks_alt: masks_alt.into_iter().map(PathBuf::from).collect(),
        masks_u,
        masks_source,
        masks_min_px,
        regions_file: regions_file.map(PathBuf::from),
        selection_test,
        spike_rounds,
        spikes_per_image,
        zone_check,
        full_image: false,
        fibres,
    };
    let inputs: Vec<PathBuf> = paths.into_iter().map(PathBuf::from).collect();
    let a = py
        .detach(|| analyze_paths(&inputs, &p))
        .map_err(PyValueError::new_err)?;
    if let Some(d) = out_dir {
        a.write(std::path::Path::new(&d))
            .map_err(PyValueError::new_err)?;
    }
    Ok((a.certificate.to_string(), a.particles_csv, a.summary))
}

/// Read an image exactly as the analysis does (TIFF, Gatan .dm3/.dm4, PNG, JPEG, ...,
/// bottom crop and data-bar detection included). Returns (width, height,
/// little-endian float32 pixels, pixel size from metadata in nm or None,
/// metadata source or None, notes).
#[pyfunction]
#[pyo3(signature = (path, crop_bottom=0, detect_databar=true))]
#[allow(clippy::type_complexity)]
fn load_image(
    py: Python<'_>,
    path: String,
    crop_bottom: usize,
    detect_databar: bool,
) -> PyResult<(
    usize,
    usize,
    Py<pyo3::types::PyBytes>,
    Option<f64>,
    Option<String>,
    Vec<String>,
)> {
    let l = py
        .detach(|| {
            crate::image_io::load_tiff(std::path::Path::new(&path), crop_bottom, detect_databar)
        })
        .map_err(PyValueError::new_err)?;
    // AFM heights are shown levelled, as the analysis sees them.
    let mut l = l;
    if l.afm_height {
        crate::afm::level(&mut l.image);
    }
    let bytes: Vec<u8> = l.image.data.iter().flat_map(|v| v.to_le_bytes()).collect();
    Ok((
        l.image.w,
        l.image.h,
        pyo3::types::PyBytes::new(py, &bytes).unbind(),
        l.metadata_pixel_size_nm,
        l.metadata_source,
        l.notes,
    ))
}

/// The image files an analysis of `paths` (files or folders) would read, in order.
#[pyfunction]
fn collect_paths(paths: Vec<String>) -> PyResult<Vec<String>> {
    let inputs: Vec<PathBuf> = paths.into_iter().map(PathBuf::from).collect();
    crate::image::collect_paths(&inputs)
        .map(|v| {
            v.into_iter()
                .map(|p| p.to_string_lossy().into_owned())
                .collect()
        })
        .map_err(PyValueError::new_err)
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(analyze, m)?)?;
    m.add_function(wrap_pyfunction!(load_image, m)?)?;
    m.add_function(wrap_pyfunction!(collect_paths, m)?)?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    Ok(())
}
