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
            border_correction: true,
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
