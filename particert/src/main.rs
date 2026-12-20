use clap::{Parser, Subcommand};
use particert_core::{analyze_paths, Params, Polarity};
use std::path::PathBuf;

#[derive(Parser)]
#[command(
    name = "particert",
    version,
    about = "Particle size from SEM/TEM images with a full uncertainty budget"
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Analyse images (TIFF, Gatan .dm3/.dm4, PNG, JPEG, BMP, GIF, WebP; files or folders) of one sample.
    Analyze {
        /// Image files, or folders containing them.
        #[arg(required = true)]
        inputs: Vec<PathBuf>,
        /// Output folder for certificate.json, particles.csv and summary.txt.
        #[arg(short, long, default_value = "particert_out")]
        out: PathBuf,
        /// Pixel size in nm (overrides metadata).
        #[arg(long)]
        pixel_size_nm: Option<f64>,
        /// Particle polarity: auto, bright (SEM) or dark (TEM bright field).
        #[arg(long, default_value = "auto")]
        polarity: String,
        /// Gaussian smoothing before thresholding (pixels). Default 1, raised
        /// automatically (up to 4) on images that are noisy for their contrast.
        #[arg(long)]
        sigma: Option<f32>,
        #[arg(long, default_value_t = 20)]
        min_area_px: usize,
        /// Relative standard uncertainty of the pixel size.
        #[arg(long, default_value_t = 0.02)]
        cal_rel_u: f64,
        /// Relative standard uncertainty of the own segmentation, from
        /// validation against expert annotation (0 = term off)
        #[arg(long, default_value_t = particert_core::params::SEGMENTATION_U)]
        segmentation_u: f64,
        /// Particle edge at this fraction of the local contrast (0.5 = half the
        /// contrast; about 0.2 reproduces manual outer-boundary tracing)
        #[arg(long, default_value_t = 0.5)]
        edge_level: f64,
        /// Edge criterion range around the edge level (fraction)
        #[arg(long, default_value_t = 0.15)]
        edge_range: f64,
        /// Standard uncertainty of the edge level, added as an edge-definition
        /// term (0 = off; 0.1 for agreement with manual tracing)
        #[arg(long, default_value_t = 0.0)]
        edge_level_u: f64,
        /// Keep low-contrast objects even when they form a separate
        /// population (background texture rejection off)
        #[arg(long)]
        no_texture_filter: bool,
        /// Do not add the uncertainty term for a separate group of small,
        /// low-contrast objects among the measured particles
        #[arg(long)]
        no_small_object_check: bool,
        /// Rows to remove at the bottom (databar) if not detected automatically.
        #[arg(long, default_value_t = 0)]
        crop_bottom: usize,
        #[arg(long, default_value_t = 2000)]
        bootstrap: usize,
        #[arg(long, default_value_t = 42)]
        seed: u64,
        /// Target relative sampling uncertainty for the N recommendation.
        #[arg(long, default_value_t = 0.01)]
        target_rel: f64,
        #[arg(long, default_value_t = 0.95)]
        aggregate_solidity: f64,
        /// Segments smaller than this fraction of the largest segment in the same agglomerate are excluded as watershed fragments
        #[arg(long, default_value_t = 0.15)]
        fragment_ratio: f64,
        /// Leave the diameter-definition term out of the combined uncertainty.
        #[arg(long)]
        no_definitional: bool,
        /// Disable the blur-curvature correction.
        #[arg(long)]
        no_blur_correction: bool,
        /// Disable the Miles–Lantuéjoul correction for border exclusion.
        #[arg(long)]
        no_border_correction: bool,
        /// Do not split touching particles (watershed).
        #[arg(long)]
        no_split: bool,
        /// Neck ratio for splitting touching particles.
        #[arg(long, default_value_t = 0.85)]
        neck_ratio: f64,
        /// Neck-ratio range for the particle-splitting uncertainty term (0 = off).
        #[arg(long, default_value_t = 0.10)]
        neck_range: f64,
        /// Save a particle label image per input (<name>_labels.tif).
        #[arg(long)]
        save_masks: bool,
        /// Folder with particle masks or label images from another tool
        /// (<image>_m.tif, _mask.tif, _labels.tif or same name).
        #[arg(long)]
        masks: Option<PathBuf>,
        /// The same tool's masks at other settings (repeat the option), for
        /// the particle-splitting uncertainty of the external segmentation.
        #[arg(long)]
        masks_alt: Vec<PathBuf>,
        /// Relative standard uncertainty of the external segmentation, from
        /// its validation against expert annotation (default 0: no term).
        #[arg(long, default_value_t = 0.0)]
        masks_u: f64,
        /// Description of the tool that made the masks (for the certificate).
        #[arg(long)]
        masks_source: Option<String>,
        /// Smallest median particle size (px) for which --masks-u was
        /// validated; below it the certificate warns (default 0: no check).
        #[arg(long, default_value_t = 0.0)]
        masks_min_px: f64,
        /// JSON file with per-image analysis regions and ignored zones:
        /// {"img.tif": {"crop": [x0, y0, x1, y1], "exclude": [[x0, y0, x1, y1]]}}
        #[arg(long)]
        regions: Option<PathBuf>,
        /// The images are AFM height maps saved as pictures: level them and
        /// take particles as the high (bright) phase. Native AFM files
        /// (.gwy, .ibw, Nanoscope .spm/.001) are recognised without it.
        #[arg(long)]
        afm: bool,
        /// Small particles on a textured support film (TEM on carbon, SEM
        /// on a rough substrate): flatten the background and detect only
        /// what stands beyond the support's noise.
        #[arg(long)]
        support: bool,
        /// Do not switch to the support-film analysis automatically.
        #[arg(long)]
        no_auto_support: bool,
        /// Skip the spike-in test for size-selective capture.
        #[arg(long)]
        no_selection_test: bool,
        /// Do not compare an analysis region with the rest of its image.
        #[arg(long)]
        no_zone_check: bool,
        /// Fibre mode: measure the diameter of fibres (electrospun mats,
        /// nanowires) instead of particles.
        #[arg(long)]
        fibres: bool,
        /// Minimum spike-in rounds per image (more are added to reach 400 spikes).
        #[arg(long, default_value_t = 4)]
        spike_rounds: usize,
        /// Spikes pasted per image and round.
        #[arg(long, default_value_t = 12)]
        spikes_per_image: usize,
        /// Do not print the summary.
        #[arg(short, long)]
        quiet: bool,
    },
}

fn main() {
    let cli = Cli::parse();
    let Cmd::Analyze {
        inputs,
        out,
        pixel_size_nm,
        polarity,
        sigma,
        min_area_px,
        cal_rel_u,
        segmentation_u,
        edge_level,
        edge_range,
        edge_level_u,
        no_texture_filter,
        no_small_object_check,
        crop_bottom,
        bootstrap,
        seed,
        target_rel,
        aggregate_solidity,
        fragment_ratio,
        no_definitional,
        no_blur_correction,
        no_border_correction,
        no_split,
        neck_ratio,
        neck_range,
        save_masks,
        masks,
        masks_alt,
        masks_u,
        masks_source,
        masks_min_px,
        regions,
        afm,
        support,
        no_auto_support,
        no_selection_test,
        no_zone_check,
        fibres,
        spike_rounds,
        spikes_per_image,
        quiet,
    } = cli.cmd;
    let run = || -> Result<String, String> {
        let p = Params {
            pixel_size_nm,
            polarity: Polarity::parse(&polarity)?,
            sigma: sigma.unwrap_or(1.0),
            auto_sigma: sigma.is_none(),
            afm,
            support,
            auto_support: !no_auto_support,
            support_k: particert_core::support::SUPPORT_K,
            min_area_px,
            cal_rel_u,
            segmentation_u,
            edge_level,
            edge_range,
            edge_level_u,
            texture_filter: !no_texture_filter,
            small_object_check: !no_small_object_check,
            crop_bottom,
            bootstrap,
            seed,
            target_rel,
            aggregate_solidity,
            fragment_ratio,
            include_definitional: !no_definitional,
            blur_correction: !no_blur_correction,
            border_correction: !no_border_correction,
            split_touching: !no_split,
            neck_ratio,
            neck_range,
            save_masks,
            masks_dir: masks.clone(),
            masks_alt: masks_alt.clone(),
            masks_u,
            masks_source: masks_source.clone(),
            masks_min_px,
            regions_file: regions.clone(),
            selection_test: !no_selection_test,
            spike_rounds,
            spikes_per_image,
            zone_check: !no_zone_check,
            full_image: false,
            fibres,
        };
        let a = analyze_paths(&inputs, &p)?;
        particert_core::prof::report();
        a.write(&out)?;
        Ok(a.summary)
    };
    match run() {
        Ok(s) => {
            if !quiet {
                print!("{s}");
            }
        }
        Err(e) => {
            eprintln!("error: {e}");
            std::process::exit(1);
        }
    }
}
