# PartiCert

**Particle size from SEM/TEM images — with a full, reproducible uncertainty budget.**

Most papers report nanoparticle size as *mean ± SD* or *mean ± SEM* measured by hand
or with ImageJ. That number hides the largest error sources: where exactly the
particle edge is, image blur, the pixel-size calibration, the choice of diameter
definition and particles touching each other. PartiCert measures the particles and
also tells you **how uncertain the result is, which source dominates and how many
more particles you need**.

Real output on one synthetic 1024² image (true mean 40.6 nm, ImageJ-calibrated TIFF):

```
Mean ECD = 40.41 nm ± 2.41 nm (U, k = 2, approx. 95 % coverage); N = 112 particles in 1 image(s)

Uncertainty budget (standard uncertainties):
  sampling                 0.865 nm   51.5 %   particle bootstrap; between-image variability NOT assessed
  edge_criterion           0.023 nm    0.0 %   spread of edge-model diameters
  calibration              0.808 nm   44.9 %   relative pixel-size uncertainty 2.00 %
  blur_correction          0.129 nm    1.1 %   mean correction +0.447 nm (effective blur sigma 1.45 px)
  touching_particles       0.000 nm    0.0 %
  diameter_definition      0.188 nm    2.4 %   ECD 40.414 nm vs mean Feret 41.064 nm
  combined (k=1)           1.206 nm

Dominant source: sampling
To reach 1.0 % relative sampling uncertainty: ~513 particles
Warnings:
  - only 112 particles measured; several hundred are commonly recommended
  - fewer than 3 images: between-image (field-of-view) variability is not included
```

## What it does

1. **Reads the scale from the file**: FEI/Thermo (`PixelWidth`), Zeiss SmartSEM
   (`Image Pixel Size`, including Zeiss palette TIFFs) and ImageJ-calibrated TIFFs.
   It removes the instrument databar automatically (from FEI metadata or by detecting
   the dark band). You can also give the pixel size by hand; if it disagrees with the
   metadata, the calibration uncertainty is enlarged.
2. **Local 50 % edge per particle**: each particle gets its own background and plateau
   level, so uneven illumination and small, blurred particles are not biased.
3. **Measures the blur from the data**: the contour is swept from 35 % to 65 % of
   the local contrast. For a Gaussian-blurred edge this gives the effective blur σ of
   every particle. It is used to correct the known inward shift of blurred convex
   contours (σ²/R) and is reported as the effective resolution.
4. **Separates touching particles**: exact distance transform, a "neck" test
   between distance maxima and marker-controlled watershed. Elongated single
   particles are not cut.
5. **Or uses your segmentation**: `--masks folder/` takes masks or label images from
   any tool (manual, ImageJ, Cellpose, SAM, a neural network). PartiCert then puts the
   uncertainty certificate on top of them.
6. **Uncertainty budget** (GUM-style, combined in quadrature, k = 2):

   | term | what it captures |
   |---|---|
   | `sampling` | cluster bootstrap over images (between-field variability), or over particles if < 3 images |
   | `edge_criterion` | how far the real edge profile departs from the Gaussian edge model |
   | `blur_correction` | ±50 % of the applied blur correction |
   | `particle_splitting` | change of the mean when the watershed cut criterion (neck ratio 0.85 ± 0.10) is stricter or looser |
   | `touching_particles` | change of the mean when the aggregate filter is stricter or looser |
   | `calibration` | pixel-size (magnification) uncertainty, default 2 % |
   | `diameter_definition` | ECD vs mean Feret diameter |

7. **Certificate**: `certificate.json` holds the inputs (SHA-256 of every image),
   parameters, results, budget, warnings and a `result_hash`. Re-running on the same
   files gives the same hash. `particles.csv` lists every particle and
   `summary.txt` is the human-readable report.

## Validation (synthetic images with known truth)

The question tested is whether *mean ± U* contains the true mean about 95 % of the time.
Each sample is three 1024² images with lognormal particles, PSF blur, noise and a
random 2 % calibration error. See [`../validation/coverage_test.py`](https://github.com/sircalch/particert/blob/main/validation/coverage_test.py).
100 independent samples per scenario:

| scenario | particles/sample | PartiCert coverage | mean ± 2·SEM coverage | PartiCert rel. U | bias | z-SD |
|---|---|---|---|---|---|---|
| clean, ~20 px particles | 330 | **94 %** | 58 % | 4.4 % | −0.5 % | 1.04 |
| blurry (PSF σ 2.5 px) | 330 | **98 %** | 56 % | 5.0 % | −0.4 % | 0.92 |
| small, ~7 px particles | 581 | **100 %** | 49 % | 14.4 % | −0.6 % | 0.31 |
| touching (≤ 20 % overlap) | 1230 | **95 %** | 34 % | 4.3 % | −0.7 % | 0.95 |
| heavily overlapping | 1054 | **91 %** | 16 % | 5.3 % | +3.0 % | 0.67 |

A z-SD near 1 means the stated uncertainty matches the real error. Below 1 the
statement is conservative, as intended for small particles, which are flagged.

## Validation on real SEM images (expert manual segmentation)

Data: 40 Zeiss SEM images of agglomerated TiO2 with manual masks from BAM
(Rühle, Krumrey & Hodoroaba, *Sci. Rep.* 11:4942, 2021; Zenodo
10.5281/zenodo.4563942, CC BY-NC-ND 4.0, analysed locally and not redistributed).
Script: [`../validation/compare_bam.py`](https://github.com/sircalch/particert/blob/main/validation/compare_bam.py).

| | PartiCert segmentation | expert masks + PartiCert budget |
|---|---|---|
| particles measured / expert | 1101 / 5581 | 5382 / 5581 |
| pooled mean ECD (expert 178.6 nm) | 226.0 ± 27.9 nm | 192.8 ± 18.3 nm |
| expert mean inside ± U, per image | 55 % | 100 % |
| per-particle ECD vs expert (median) | +3.2 % (r = 0.62) | +7.4 % (r = 0.98) |
| dominant source | touching particles | diameter definition |

* **Size-selection bias with PartiCert's own segmentation in dense agglomerates.**
  The particles it accepts are measured well (median +3.2 % vs the expert, the
  same edge offset as below), but it accepts large, cleanly separable particles far
  more often than small ones (in a 20-image audit: 44 % of 300–400 nm particles vs
  4 % of 80–120 nm). The pooled mean is therefore 27 % above the expert's, and this
  selection effect is **not yet in the uncertainty budget**. For dense agglomerates
  use `--masks` with a better segmentation (e.g. a neural network): with the
  expert's masks the expert mean is inside ± U in every image.
* A visual audit found that the watershed left small convex pieces of large
  particles that passed the shape filter; v0.1.1 excludes them as fragments
  (segments < 15 % of the largest one in the same agglomerate, `--fragment-ratio`).
* With the expert's segmentation, the local 50 % physical edge gives diameters
  **+3.4 % larger** than the manual tracing for isolated particles (median, n = 109).
  This is a systematic edge-definition difference that usual reports do not show.

Known limitations of v0.1: classical segmentation struggles with dense agglomerates
of irregular particles (use `--masks` with a better segmentation). Heavily overlapping
particles leave a +3 % bias; the `particle_splitting` term brings coverage to 91 %,
slightly below the nominal 95 %. There is no OCR
of burned-in scale bars and no `.dm3/.emd` reader yet. Particles smaller than
about 3× the blur σ are not blur-corrected (a warning is shown).

## Install and use

Command line (Rust):

```bash
cargo install particert
particert analyze images_folder/ --out results
particert analyze img1.tif img2.tif --pixel-size-nm 1.95 --polarity dark   # TEM bright field
particert analyze images_folder/ --masks my_masks/ --out results         # your own segmentation
particert analyze images_folder/ --save-masks                             # write label images to check
```

Python:

```bash
pip install particert
```

Prebuilt wheels are available for Windows, Linux (x86_64, aarch64) and macOS (Intel, Apple Silicon), Python ≥ 3.9.

```python
import particert
res = particert.analyze("images_folder/", out_dir="results")
print(res.summary)
df = res.particles()      # pandas DataFrame
```

## How to cite

A preprint is in preparation. Until then, please cite the software:

> Monreal Hernández, A. (2026). *PartiCert: SEM/TEM nanoparticle sizing with an
> automatic uncertainty budget* (v0.1.0) [Computer software]. Zenodo.
> https://doi.org/10.5281/zenodo.25140351

The DOI above always resolves to the latest version; version 0.1.0 specifically is
https://doi.org/10.5281/zenodo.25140352.

## License

MIT © Andrés Monreal Hernández
