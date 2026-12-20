//! PartiCert: particle size from SEM/TEM images with a full, reproducible
//! uncertainty budget (calibration, edge criterion, diameter definition,
//! sampling).

// `!(x > 0.0)` is used on purpose throughout: unlike `x <= 0.0` it also
// rejects NaN.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

pub mod afm;
pub mod analysis;
mod annotations;
mod budget;
pub mod dm;
pub mod fibre;
mod fibre_analysis;
#[cfg(test)]
mod golden;
mod image;
pub mod image_io;
pub mod local;
pub mod measure;
pub mod params;
pub mod prof;
#[cfg(test)]
mod props;
pub mod regions;
pub mod segment;
mod selection;
pub mod split;
pub mod stats;
pub mod support;
#[cfg(test)]
mod testutil;
pub mod text;
pub mod texture;

#[cfg(feature = "python")]
mod python;

pub use analysis::{analyze_paths, Analysis, Params, Polarity};
