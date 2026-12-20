//! Analysis parameters and their validation.

use std::path::PathBuf;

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

/// Default relative standard uncertainty of the own segmentation. Fitted on
/// the calibration half of 153 expert-annotated SEM scans (Possart et al.,
/// Zenodo 10.5281/zenodo.23770920) as the smallest value giving 95 %
/// coverage of the expert mean by the certified intervals; held-out half:
/// 34/35. Images of another kind may need another value (set it from your
/// own validation; 0 removes the term).
pub const SEGMENTATION_U: f64 = 0.04;

#[derive(Clone, Debug)]
pub struct Params {
    /// Pixel size in nm given by the user; overrides metadata.
    pub pixel_size_nm: Option<f64>,
    pub polarity: Polarity,
    /// Gaussian smoothing before thresholding, in pixels.
    pub sigma: f32,
    /// Raise the smoothing per image when its noise after `sigma` is high
    /// compared with the particle contrast (set when the user gave no sigma).
    pub auto_sigma: bool,
    /// The images are AFM height maps (exported as pictures): level them
    /// (plane and scan-line offsets) and take particles as the high phase.
    /// Native AFM files (.gwy, .ibw, Nanoscope) are always treated so.
    pub afm: bool,
    /// Small particles on a textured support film (TEM on carbon, SEM on a
    /// rough substrate): flatten the slowly varying background and detect
    /// only what stands beyond the support's noise (median ± 4 robust SD).
    pub support: bool,
    /// Use the support-film analysis automatically when the ordinary one
    /// leaves most of the foreground in unresolved aggregates and the
    /// support-film analysis does not.
    pub auto_support: bool,
    /// Support-film detection threshold in robust SDs of the support (4);
    /// 3 and 5 are re-run for the `support_threshold` uncertainty term.
    pub support_k: f32,
    pub min_area_px: usize,
    /// Relative standard uncertainty of the pixel size (magnification calibration).
    pub cal_rel_u: f64,
    /// Relative standard uncertainty of PartiCert's own segmentation, from
    /// validation against expert annotation (scatter not explained by the
    /// modelled terms). Not applied with --masks.
    pub segmentation_u: f64,
    /// Edge level: the particle edge is placed at this fraction of the local
    /// contrast between background and particle (0.5: half the contrast,
    /// which keeps a blurred straight edge in place; lower values give the
    /// larger, outer outline that manual tracing tends to follow).
    pub edge_level: f64,
    /// Edge criterion: threshold swept over `edge_level` ± `edge_range`.
    pub edge_range: f64,
    /// Standard uncertainty of the edge level itself (definitional): how
    /// consistently a reference method puts the edge, e.g. the spread of
    /// manual tracings. 0 = the edge level is part of the measurand's
    /// definition and adds no term.
    pub edge_level_u: f64,
    /// Reject the low-contrast population as background texture when the
    /// object contrasts form two clearly separate populations.
    pub texture_filter: bool,
    /// Add an uncertainty term when the measured particles of an image hold
    /// a separate group of small, low-contrast objects.
    pub small_object_check: bool,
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
    /// Correct the mean for border exclusion (Miles–Lantuéjoul weights):
    /// particles touching the image border are dropped, which removes large
    /// particles more often than small ones.
    pub border_correction: bool,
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
    /// Folders with the same tool's segmentation at other settings (for
    /// Cellpose: the diameter -20 % and +20 %). Their mean ECDs give the
    /// `particle_splitting` term for the external segmentation.
    pub masks_alt: Vec<PathBuf>,
    /// Relative standard uncertainty of the external segmentation, from the
    /// tool's validation against expert annotation (0: not stated, no
    /// term; the certificate warns).
    pub masks_u: f64,
    /// What produced the external masks (shown in the certificate).
    pub masks_source: Option<String>,
    /// Smallest median particle size (px) for which `masks_u` was
    /// validated; below it the certificate warns (0: no check).
    pub masks_min_px: f64,
    /// JSON file with per-image analysis regions and ignored zones (see
    /// regions.rs).
    pub regions_file: Option<PathBuf>,
    /// Spike-in recovery test for size-selective capture by the own
    /// segmentation (skipped with external masks).
    pub selection_test: bool,
    pub spike_rounds: usize,
    pub spikes_per_image: usize,
    /// When an image is cropped to an analysis region, also measure the
    /// rest of the image and compare (is the region representative?).
    pub zone_check: bool,
    /// Internal: ignore the analysis regions' crop (keep ignored zones and
    /// manual corrections); used by the zone check.
    pub full_image: bool,
    /// Fibre mode: measure fibre diameters instead of particles.
    pub fibres: bool,
}

impl Default for Params {
    fn default() -> Self {
        Params {
            pixel_size_nm: None,
            polarity: Polarity::Auto,
            sigma: 1.0,
            auto_sigma: false,
            afm: false,
            support: false,
            auto_support: true,
            support_k: crate::support::SUPPORT_K,
            min_area_px: 20,
            cal_rel_u: 0.02,
            segmentation_u: SEGMENTATION_U,
            edge_level: 0.5,
            edge_range: 0.15,
            edge_level_u: 0.0,
            texture_filter: true,
            small_object_check: true,
            crop_bottom: 0,
            bootstrap: 2000,
            seed: 42,
            target_rel: 0.01,
            aggregate_solidity: 0.95,
            fragment_ratio: 0.15,
            include_definitional: true,
            blur_correction: true,
            border_correction: true,
            split_touching: true,
            neck_ratio: 0.85,
            neck_range: 0.10,
            save_masks: false,
            masks_dir: None,
            masks_alt: Vec::new(),
            masks_u: 0.0,
            masks_source: None,
            masks_min_px: 0.0,
            regions_file: None,
            selection_test: true,
            spike_rounds: 4,
            spikes_per_image: 12,
            zone_check: true,
            full_image: false,
            fibres: false,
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
        fin("segmentation_u", self.segmentation_u, 0.0, 1.0, false, true)?;
        fin("edge_level", self.edge_level, 0.05, 0.95, false, false)?;
        fin("edge_range", self.edge_range, 0.0, 0.45, true, false)?;
        if !(self.edge_level_u >= 0.0 && self.edge_level_u <= self.edge_range) {
            return Err(format!(
                "edge_level_u must be in [0, edge_range] = [0, {}] (got {})",
                self.edge_range, self.edge_level_u
            ));
        }
        if self.edge_level - self.edge_range < 0.01 || self.edge_level + self.edge_range > 0.99 {
            return Err(format!(
                "edge_level ± edge_range must stay within [0.01, 0.99] (got {} ± {})",
                self.edge_level, self.edge_range
            ));
        }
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
        fin("masks_u", self.masks_u, 0.0, 1.0, false, true)?;
        fin(
            "masks_min_px",
            self.masks_min_px,
            0.0,
            f64::MAX,
            false,
            true,
        )?;
        if !self.masks_alt.is_empty() && self.masks_dir.is_none() {
            return Err(
                "masks_alt needs masks_dir (alternative segmentations of the same external tool)"
                    .to_string(),
            );
        }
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
