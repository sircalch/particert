//! PartiCert: particle size from SEM/TEM images with a full, reproducible
//! uncertainty budget (calibration, edge criterion, diameter definition,
//! sampling).

pub mod analysis;
pub mod image_io;
pub mod local;
pub mod measure;
pub mod segment;
mod selection;
pub mod split;
pub mod stats;

#[cfg(feature = "python")]
mod python;

pub use analysis::{analyze_paths, Analysis, Params, Polarity};
