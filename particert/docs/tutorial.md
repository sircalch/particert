# PartiCert tutorial

From a folder of SEM or TEM images to a particle-size result with a stated,
checked uncertainty, in about ten minutes. Every command below runs as written;
step 1 makes its own test images, so nothing has to be downloaded.

Prefer not to use the command line? The **PartiCert app** does the same from
a page in your browser: download the executable for your system from the
[releases page](https://github.com/sircalch/particert/releases) (no Python
needed) or run `pip install "particert[gui]"` and `particert-gui`. The
sections below still explain how to read the result and what to do when it
is not certified.

1. [Install](#1-install)
2. [Make three test images](#2-make-three-test-images)
3. [Analyse them from the command line](#3-analyse-from-the-command-line)
4. [Read the result](#4-read-the-result)
5. [Report and PDF certificate](#5-report-and-pdf-certificate)
6. [The same from Python](#6-the-same-from-python)
7. [When the result is NOT CERTIFIED](#7-when-the-result-is-not-certified)
8. [Your own images](#8-your-own-images)
9. [Using a segmentation from another tool](#9-using-a-segmentation-from-another-tool)
10. [Zones, panels and corrections by hand](#10-zones-panels-and-corrections-by-hand)
11. [AFM height images](#11-afm-height-images)
12. [Reproducibility](#12-reproducibility)

## 1. Install

Python (API, HTML report, PDF certificate, pandas tables):

```bash
pip install "particert[report,table]"
```

Command-line program (needs the Rust toolchain):

```bash
cargo install particert
```

Both run the same Rust core and give identical results. Sections 3 and 6 show
the command line and the Python API; use either.

## 2. Make three test images

Three 1024 × 1024 fields of bright particles (true mean diameter about 40 nm at
2 nm per pixel), slightly blurred and noisy, like a clean SEM image. Save as
`make_images.py` and run it:

```python
import numpy as np, tifffile, pathlib

rng = np.random.default_rng(1)
out = pathlib.Path("demo_images"); out.mkdir(exist_ok=True)
yy, xx = np.mgrid[0:1024, 0:1024] + 0.5
truth = []
for i in range(3):
    img = np.zeros((1024, 1024))
    placed = []
    while len(placed) < 150:
        r = rng.lognormal(np.log(10.0), 0.2)          # radius in px
        c = rng.uniform(r + 6, 1024 - r - 6, 2)
        if all(np.hypot(*(c - p[:2])) > r + p[2] + 4 for p in placed):
            placed.append((*c, r))
            img = np.maximum(img, np.clip(r + 0.5 - np.hypot(yy - c[0], xx - c[1]), 0, 1))
    truth += [2 * p[2] * 2.0 for p in placed]        # diameter in nm
    k = np.exp(-np.arange(-3, 4) ** 2 / 2); k /= k.sum()
    img = np.apply_along_axis(lambda v: np.convolve(v, k, "same"), 0, img)
    img = np.apply_along_axis(lambda v: np.convolve(v, k, "same"), 1, img)
    level = 40 + 150 * img + rng.normal(0, 8, img.shape)
    tifffile.imwrite(out / f"field{i}.tif", np.clip(level, 0, 255).astype(np.uint8))
print(f"true mean diameter: {np.mean(truth):.2f} nm")
```

## 3. Analyse from the command line

```bash
particert analyze demo_images/ --pixel-size-nm 2.0 --out demo_out --save-masks
```

`--pixel-size-nm` is needed here only because these synthetic TIFFs carry no
scale. Real FEI/Thermo, Zeiss and ImageJ-calibrated TIFFs are read automatically
(section 8). `--save-masks` keeps a label image per input for the report.

The output folder holds:

| file | what it is |
|---|---|
| `certificate.json` | the full machine-readable record (schema: [`schema/certificate.schema.json`](../schema/certificate.schema.json)) |
| `summary.txt` | the same in plain text |
| `particles.csv` | one row per detected object: size, shape, and why it was or was not measured |
| `<image>_labels.tif` | the particle labels (with `--save-masks`) |

## 4. Read the result

The **statement** (in `summary.txt`, and in `certificate.json` as
`result.statement`) reads, for the test images above:

```
Mean ECD = 40.34 nm ± 1.70 nm (U, k = 2.00, approx. 95 % coverage); N = 450 particles in 3 image(s)
```

The true mean of the drawn particles is 40.25 nm: inside the stated interval.

* **Measurand**: the number-weighted mean equivalent circular diameter (ECD,
  the diameter of the circle with the particle's projected area) of the isolated
  particles, edge at 50 % of the local contrast, corrected for particles lost at
  the image border.
* **U** is the expanded uncertainty: about 95 % of such statements contain the
  true value. It combines every source in the budget: sampling (field-to-field
  variability), calibration, the edge criterion, blur, splitting of touching
  particles, the aggregate filter, size-selective capture, the diameter
  definition and the border correction.
* **k** is the coverage factor, t95 of the effective degrees of freedom, never
  below 2. With few images and a dominant sampling term it grows.

Before stating the result PartiCert checks it:

| check | what fails it |
|---|---|
| Monte Carlo propagation (JCGM 101) | mean ± U does not contain the Monte Carlo 95 % interval: U is enlarged |
| spike-in size-selection test | particles of some sizes are captured more often than others |
| unresolved aggregates | more than half of the foreground area could not be separated and measured |
| complete budget | a source cannot be evaluated (e.g. particles too small for the edge sweep) |
| number of particles | fewer than 30 measured |

Only a result that passes them all is **certified**.

## 5. Report and PDF certificate

```python
import particert
particert.report("demo_out", "demo_images/")   # demo_out/report.html
particert.certificate_pdf("demo_out")          # demo_out/certificate.pdf
```

* `report.html` is one self-contained file laid out as a measurement report:
  item and method, result, the images with every detected object outlined
  (point at one to see its measurements and why it was or was not measured),
  the size distribution, the uncertainty budget with the basis of every
  component, the validity checks, remarks, and the input-file hashes. It
  prints on A4.
* `certificate.pdf` holds the same report (without the images) for archiving
  or for a paper's supporting information.

## 6. The same from Python

```python
import particert

res = particert.analyze("demo_images/", out_dir="demo_out",
                        pixel_size_nm=2.0, save_masks=True)
print(res)                              # the statement
res.mean_nm, res.expanded_uncertainty_nm
res.certificate["result"]["certified"]  # True / False
res.certificate["uncertainty_budget"]   # every term, with its basis
df = res.particles()                    # pandas DataFrame, one row per object
df[df.included].ecd_nm.describe()
```

Keyword arguments mirror the command-line options (`polarity="dark"`,
`min_area_px=30`, `masks_dir=...`, `selection_test=False`, ...).

## 7. When the result is NOT CERTIFIED

PartiCert never hides a failed check: the statement then starts with
`NOT CERTIFIED (reason)` and says what *can* be claimed.

| reason | what it means | what to do |
|---|---|---|
| `size-selective capture` | the segmentation finds particles of some sizes more readily than others, so the captured particles are a biased sample; a **range** for the population mean is given | trace the particles with a better tool and use `--masks` (section 9) |
| `mostly unresolved aggregates` | most of the foreground lies in clumps that could not be split; often background texture or shading segmented with the particles. **No interval** is claimed | look at the report: if the background is segmented, check the polarity and crop; for dense agglomerates use `--masks` |
| `too few particles` | fewer than 30 measured: no reliable sampling uncertainty. **No interval** is claimed | add images |
| `incomplete uncertainty budget` | a source could not be evaluated (named in the warnings) | usually particles too small for the pixel size: image at higher magnification |

The HTML report shows which objects were measured and which were left out (and
why), which is the fastest way to see what went wrong.

**Small particles on a grainy support film** (HRTEM on carbon, noisy SEM):
if most of the foreground is "unresolved aggregates" on a noisy image,
PartiCert tries the support-film analysis by itself (the certificate's
warnings say so). You can force it with `--support` (Python:
`support=True`) or turn it off with `--no-auto-support`.

## 8. Your own images

```bash
particert analyze my_sample/ --out my_result
```

* **Scale**: read from FEI/Thermo (`PixelWidth`), Zeiss SmartSEM (`Image Pixel
  Size`), ImageJ-calibrated TIFFs and Gatan `.dm3`/`.dm4` files (no
  conversion needed). PNG, JPEG, BMP, GIF and WebP are read too but have no
  scale, so give `--pixel-size-nm` (in the app: draw a line along the scale
  bar); prefer TIFF over JPEG (lossy). Scale bars and text drawn into the image
  are masked automatically (see the notes in the certificate). If you also pass `--pixel-size-nm` and it
  disagrees with the metadata, the calibration uncertainty is enlarged.
  The default relative calibration uncertainty is 2 % (`--cal-rel-u`); use your
  instrument's value if you know it.
* **Databar**: removed automatically for FEI files and when a dark band is found;
  otherwise `--crop-bottom <rows>`.
* **Polarity**: bright particles (SEM) or dark particles (TEM bright field) are
  detected automatically; force with `--polarity bright|dark`.
* **One sample per run**: all images in one run are treated as fields of the same
  sample. Use several images (3 or more) so field-to-field variability enters
  the sampling term; with fewer, a warning says it is missing.
* **How many particles?** `certificate.json` → `recommendation` estimates the
  particles and images needed for a 1 % sampling uncertainty (`--target-rel`).

* **Grainy substrates**: if the background texture is detected as particles,
  PartiCert rejects it when its contrast is clearly separate from that of the
  particles, and says so in the warnings. If faint objects that are real
  particles were rejected, rerun with `--no-texture-filter`.
* **Small faint objects**: if the warnings report a separate group of small,
  low-contrast objects, look at them in the overlay. The result includes them,
  with the difference to the mean without them in the uncertainty. If they are
  debris and not particles, segment with another tool and use `--masks`.
* **Segmentation term**: with PartiCert's own segmentation, the budget holds a
  4 % `segmentation` term from validation against expert annotation of SEM
  scans. If you have compared PartiCert with careful manual tracing on your
  own type of images, set `--segmentation-u` to what that comparison shows
  (0 removes the term).
* **Edge definition**: by default the particle edge is at 50 % of the local
  contrast, which does not depend on the microscope's blur. Manual tracing puts
  the edge further out (about 20 % of the contrast) and less consistently. To
  get results comparable with manually traced sizes, use
  `--edge-level 0.2 --edge-level-u 0.1` (Python: `edge_level=0.2,
  edge_level_u=0.1`); the second option adds the tracing inconsistency to the
  uncertainty. See the README section *Edge definition*.
* **High-resolution TEM**: shot noise and lattice fringes are finer than the
  particles. Smooth more: `--sigma` about 0.8 nm expressed in pixels (e.g.
  `--sigma 10` at 0.082 nm/px). On particles on a thin film this sized Au
  particles within 4 % of expert annotation; on a textured carbon support the
  support breaks into many small objects and the result is NOT CERTIFIED.
  See the README section *Beyond SEM*.
* **Fluorescence and other light microscopy**: works as is (bright objects on a
  dark background); give the pixel size or `--pixel-size-nm 1` to work in
  pixels.

## 9. Using a segmentation from another tool

For dense agglomerates, irregular particles or difficult backgrounds, segment with
a better tool (manual tracing, ImageJ, Cellpose, SAM, a trained network) and let
PartiCert put the measurement and the uncertainty budget on top:

```bash
particert analyze my_sample/ --masks my_masks/ --out my_result
```

`my_masks/` holds one mask or label image per input, named `<image>.tif`,
`<image>_m.tif`, `<image>_mask.tif` or `<image>_labels.tif`. Binary masks are
labelled by connectivity; label images keep their labels. The splitting of
touching particles is then the other tool's responsibility (and not in the
budget), and the spike-in test is skipped.

## 10. Zones, panels and corrections by hand

A JSON file (`--regions`, Python `regions_file=`) gives, per image file
name, the part to analyse, the zones to ignore, the image's own pixel size
and manual corrections. All coordinates are pixels of the stored image
(data bar included):

```json
{"sample_01.tif": {"crop": [0, 0, 1024, 700],
                   "exclude": [[800, 600, 1000, 690]],
                   "pixel_size_nm": 1.95,
                   "add": [[640, 410, 25]],
                   "remove": [[312, 140]],
                   "cut": [[500, 220, 512, 260]],
                   "join": [[90, 400, 110, 404]]}}
```

```bash
particert analyze my_sample/ --regions regions.json --out my_result
```

* `crop`: only this rectangle is analysed (its edges act as the image
  border, with the usual border correction).
* `exclude`: rectangles filled with the surrounding background; objects
  touching them are dropped and counted in `excluded.touching_ignored_zones`.
* `add`: `[x, y, r]`, a particle the detection missed, marked by a rough
  circle; its outline is then found at the local edge like any other.
* `remove`: the object under each point is dropped (`excluded.removed_by_hand`).
* `cut`: a line that separates touching particles.
* `join`: a line across the pieces of one particle; they are measured as
  one, with the gap between them filled up to their convex outline.

The app writes this file for you (*Zones…*, *Scale…*, *Split panels* and the
Remove / Cut / Join tools of the detection preview, on any of the images:
the arrows of the preview go from one image to the next). The certificate records
the region of every image. Without a regions file the results are unchanged.

## 11. AFM height images

Open the native file of the instrument, or the Gwyddion `.gwy` saved from
it: Asylum/Oxford `.ibw` and Bruker Nanoscope `.spm`, `.000`, `.001`, …
are read directly. PartiCert picks the height channel (Height, HeightRetrace,
ZSensor), reads the scan size (no scale bar needed), and

* levels the image: a plane and the offset of every scan line are fitted to
  the substrate only, with the particles masked out;
* detects particles as the parts standing above the substrate by more than
  4 robust standard deviations of its roughness (ripples, terraces and
  grains stay background);
* measures each particle's height: its maximum minus the median of the
  substrate around it. `particles.csv` gets a `height_nm` column and the
  certificate an `afm_height` block (mean, SD, median, n).

```
particert analyze sample.gwy --out afm_result
```

The lateral size (ECD, Feret) of an AFM image is the particle convolved
with the tip: for round particles smaller than about ten tip radii the
height is the better diameter.

For an AFM image saved as a picture (PNG, JPEG; grey or a colour map such as
jet, turbo, afmhot or viridis) choose the *AFM* preset in the app or pass
`--afm` and the pixel size. Colour maps are converted back to their
colour-scale position, so the 50 % edge is in height, not in brightness.
Heights are not reported for pictures (their z scale is not stored).

## 12. Reproducibility

`certificate.json` records the SHA-256 of every input image, every parameter,
the PartiCert version and a `result_hash` over all of them. Running the same
version on the same files with the same parameters gives the same hash, on any
machine. Cite the version you used (see the README's *How to cite*).
