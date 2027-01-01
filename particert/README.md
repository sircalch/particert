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

## The app: no command line needed

PartiCert also runs as an app in your web browser (English and Spanish):
drop the images, check the scale, look at what is detected, and press
**Measure** to get the result with its uncertainty, the interactive report
and the printable certificate (PDF). Everything runs on your computer; no
image is uploaded anywhere.

* **Without Python**: download `PartiCert-windows-x64.exe` (or the macOS /
  Linux file) from the [releases page](https://github.com/sircalch/particert/releases)
  and double-click it. The app opens in your browser; press **Quit**, or just
  close the tab (it stops by itself a few minutes later).
  Windows may say *"Windows protected your PC"*: the program is not yet signed
  with a code-signing certificate, which Windows asks of every new program.
  Click *More info* → *Run anyway*. (macOS: the first time, right-click the
  file and choose *Open*.)
* **With Python**: `pip install "particert[gui]"`, then run `particert-gui`.

The app reads TIFF, JPEG, PNG (and BMP, GIF, WebP) images from any SEM,
TEM or light microscope, Gatan `.dm3` / `.dm4` files and AFM height data
(Gwyddion `.gwy`, Asylum `.ibw`, Bruker Nanoscope `.spm`/`.001`). It takes the pixel
size from the file when the microscope stored it; otherwise you draw a line
along the scale bar in the image and type its length. It removes SEM data
bars, ignores scale bars and text drawn into the image, and has presets for
SEM/TEM, high-resolution TEM, fluorescence and AFM images.

* **Densely agglomerated particles (Cellpose)**: a check box that appears
  when Cellpose is installed (`pip install "particert[cellpose]"`, then
  `particert-gui`); see *Dense agglomerates* below. Works with zones, panels
  and the preview. The standalone executables do not include Cellpose (it
  would make them larger than 1 GB).
* **Zones**: draw the part of the image to measure and the zones to ignore
  (a label, a support film, a damaged area); particles touching an ignored
  zone are left out and counted. When only part of an image is measured, the
  rest of it is measured too and compared (zone check): the certificate,
  report and app say whether the chosen part is representative, differs
  slightly (within U), or is selective (the result then describes only that
  part). `--no-zone-check` / `zone_check=False` skips it.
* **Figures with several panels** (as in journal figures) are split into
  one image per panel, each with its own scale bar. A zoomed inset framed
  by a white or black line in a corner of the image is left out (it has its
  own scale), and white or black label boxes holding the panel letter are
  masked. Letters, numbers and words drawn into the image (data bar, scale
  bar label, axis labels) are found as lines of text and ignored, so they
  are never measured as particles. A figure that still holds several panels
  (white or black gutters across it) is not certified until it is split,
  and neither is a set of objects that falls in two size groups at least
  8 times apart (a large particle with specks of dust, for example).
* **Corrections by hand** on the detection preview of every image (step
  through the images with the arrows): *Add* a particle the
  detection missed (draw a rough circle; PartiCert finds its exact edge),
  *Remove* an object, *Cut* touching particles apart, *Join* the pieces of
  one particle. Every correction is recorded in the certificate.
* **AFM**: native height files give the scale and calibrated heights by
  themselves; the image is levelled (plane and scan-line offsets fitted to
  the substrate, particles masked out) and particles must stand clearly
  above the substrate roughness. The report gives each particle's height
  above the local substrate and the mean height, besides the lateral size
  (which the tip widens). AFM pictures (PNG/JPEG, grey or colour maps such
  as jet, turbo, afmhot, viridis) are levelled with the *AFM* preset
  (`--afm`) and need the pixel size.
* **Small particles on a grainy support film** (HRTEM on amorphous carbon,
  noisy SEM): when the ordinary analysis of a noisy image leaves most of the
  foreground in unresolved aggregates, PartiCert flattens the support
  (thickness and shading removed with the particles masked out) and detects
  only what stands beyond the support's own noise (median ± 4 robust SD).
  The choice of that threshold (3 / 4 / 5 SD) is a term of the budget
  (`support_threshold`). Force it with `--support`, turn it off with
  `--no-auto-support`.
* **Images as people have them**: white page margins and white information
  panels (instrument text boxes, figures cut from papers) are removed;
  densely packed particles that cover most of the image are recognised as
  the particles (not the gaps between them); grainy or JPEG images get more
  smoothing automatically, never more than a quarter of the particle radius.
* **"Can I trust this result?"**: the report, the PDF and the app open with
  a plain-language traffic light (English/Spanish) over eight questions —
  were the particles found, is the scale right, are they large enough in
  the image, were small and large ones found equally, is the measured area
  representative, enough particles and images, one kind of particle, is the
  uncertainty statement sound — each with what was found and what to do.
* **Fibres** (`--fibres`; app: kind of images *Fibres*): electrospun mats,
  nanowires and filaments. The fibre centrelines are traced on the image's
  ridges (so a fibre lying on another is still found), split at the
  crossings, and each fibre piece's diameter is read across it at 50 % of
  the local contrast and corrected for blur. Pieces narrower than the blur
  and pairs of fibres lying side by side are left out and reported. The
  certificate gives the mean diameter ± U (sampling, scale, edge
  definition, blur correction, side-by-side fibres) and the same "Can I
  trust this result?" check. A particle run that looks like a fibre mat
  suggests this mode (a hint: one of 35 agglomerated particle images
  checked also triggered it). Validated on synthetic mats of known
  diameter (`validation/fibre_study.py`), and tried on 10 open-licence
  web micrographs of fibres and nanowires. It is for separate fibres: if
  the measured pieces cover under 3 % of the fibre-coloured area (fibres
  in bundles, films, particles), the result is not certified.
* **Colour marks** (frames, arrows, boxes drawn in colour on a grey
  micrograph) are recognised and left out, like the scale bar and text.
* **Shape**: the report classifies particles as round, square/cube,
  triangle, hexagon, rod or irregular, gives the edge length of faceted
  particles, the aspect ratio and the roundness, and its histogram can show
  ECD, edge length, Feret diameters or aspect ratio. Rod length (maximum
  Feret), rod width (from the area, rounded ends), rod aspect ratio and the
  edge length of each faceted class come with an expanded uncertainty built
  from the same budget (edge placement scaled to each measurand, end shape
  of rods, class thresholds). On synthetic rods and plates (blur 0.7-1.8 px,
  30 samples per shape) mean ± U held the true mean in every case; without
  the expert-validated segmentation term, which synthetic images do not
  exercise, 90 % for rods 10 px wide and 100 % otherwise
  (`validation/shape_study.py`, results in `validation/results/`).

## Measure anything by hand

To place every point yourself, as in ImageJ, choose *Puntos*: distance, curve
length, radius and diameter (3 or more points of a rim or arc), angle, area and
perimeter. Nothing is moved, each value comes in pixels and in units with its
uncertainty, and a short arc honestly gives a large uncertainty for the radius.
Limits measured against expert masks (`validation/results/manual_benchmark.txt`):
separate objects are within a few percent; in clusters, install
`particert[cellpose]` (8 % instead of over 100 % on TiO2) and click each particle;
on noisy or grainy images many lines find no matching edge, and the stated
uncertainty can be too small.

In every way of measuring, step 1 is the scale: type what the scale bar is
worth and drag along the bar or ruler. It is kept when you change mode.

For what the automatic modes do not cover (film thickness, pore size, rod
length, grain size, odd shapes), open **Medir a mano / Manual** in the app and
draw a line across it. As in ImageJ you choose what to measure, but each end
is snapped to the edge, so the value does not depend on how carefully you
clicked, and the mean comes with its uncertainty and a report. On synthetic
bars with sloppy clicks the scatter of single lines was 0.1-2.4 % against 6-43 %
for the clicks themselves. Lines much longer than the object are handled too
(mean within 1.2 %).

Set the scale first with *Calibrar con la barra de escala*: trace the bar and
type its value. Each clicked object is also given a shape (sphere, cube, rod
with length and diameter, star, irregular...) and, if it has a hollow centre
or a core, its inner diameter and wall. Shape names are a suggestion to check
by eye. In a clump of touching particles the clicked one is cut out when it can
be told from the others, always marked to be checked; if the whole clump is
outlined, click each particle or draw lines across them.

For areas, choose *Área* and click inside each object (particle, pore, grain,
plate): it is outlined on its own and you get area, equivalent diameter and
Feret diameters. On synthetic shapes the diameter was within 1 % on average
from 40 px up and 1-3 % low at 10-20 px. Tick *Separar partículas juntas
(Cellpose)* for objects that touch and for AFM images, and click each particle
once: if Cellpose joined two, the clicks divide them (74 % right on public SEM and
TEM images, always marked to be checked, `validation/results/cellpose_share.txt`). Tick *Granos en
contacto* for grains with no background between them (never certified).

Lines on soft, dome-shaped objects come out short at half height (bacteria in
AFM: 14 %, only 22 % of lines within 10 % of the annotation). The certificate
says "soft edges" when that may be happening; choose *Borde exterior* if you mean
the base of the object (bacteria: 4 % short or less). Lines on TEM images can
also come out 6-9 % short with sharp edges, and nothing marks that
(`validation/results/soft_edges.txt`).

Measured against annotated public images, one click per object
(`validation/results/manual_benchmark.txt`); "right" is the share of objects
whose outline matched the annotation:

| Images | Right | Median diameter error |
|---|---|---|
| AFM, circles, hexagons, squares (158), Cellpose | 100 % | 2.6 % |
| AFM, bacilli and cocci (154), Cellpose | 90 % | 6.0 % |
| SEM particles of many shapes (116), Cellpose | 91 % | 3.8 % |
| Gold nanorods, TEM (107), without Cellpose* | 98 % | length 0.3 %, width 1.2 % |
| CsPbBr3 nanocrystals of 6-8 nm, STEM (132), without Cellpose* | 81 % | 8 % |
| Grains in contact, three materials, grain mode | 68-78 % | |

\* Used while improving the program, so not an independent test. The rods are
compared with a plain threshold and the nanocrystals with the authors' ImageJ
mask, not with annotations; nearly all nanocrystals are marked to be checked
(`validation/results/real_rods_crystals.txt`).

Limits: about 1 grain in 4 to 1 in 3 is wrong, so check the orange outlines;
without Cellpose, a click on grainy background (HRTEM on carbon) can still return
an object, marked to check (25 of 432 clicks on Pd/C, 3 of 240 on Au/Ge,
`validation/results/grain_click.txt`; 1 of 72 on clean images); agglomerates with no visible boundary are not
separated; a particle cut out of a clump is often wrong on cells and dense TiO2
(`validation/results/isolate_click.txt`); an outline without a mark can still join
two particles or take only a part of one, so look at every outline; a white
information strip across the image is taken as a border, but a particle it cuts
off can still be measured (about 1 line in 6); scale bars and letters drawn on the
image are left out, but grey, very small or lone letters can still be measured
(1 click in 6, nearly always marked; by the threshold, 1 in 5, mostly without a mark; `validation/results/drawn_click.txt`); an automatic threshold finds only
about a third of the particles in SEM images like ours
(`validation/results/threshold_level.txt`); in a core-shell particle one click finds the core, not the outer
shell (draw a line across the shell with *Ajustar los extremos al borde*
unchecked); two clicks in one object of uneven grey can split it, with a warning.

### As in ImageJ

On the same page: **Points** has oval, tilted ellipse and freehand outlines,
besides distance, curve length, angle, circle and polygon. **Threshold**
measures every particle on one side of a grey level (automatic by Otsu or a
slider, 0-255), with smallest and largest area, minimum circularity, exclusion
of edge objects, hole filling and watershed separation.

## What it does

1. **Reads the scale from the file**: FEI/Thermo (`PixelWidth`), Zeiss SmartSEM
   (`Image Pixel Size`, including Zeiss palette TIFFs), ImageJ-calibrated TIFFs and
   Gatan DigitalMicrograph `.dm3`/`.dm4` files (image and calibration read directly;
   checked against the rosettasciio reader on 29 test files: identical pixels and
   pixel sizes; complex images, spectra and stacks are refused).
   PNG, JPEG, BMP, GIF and WebP are read too, but carry no scale: give the pixel
   size, or in the app draw a line along the scale bar. JPEG compression can
   move edges, so use TIFF when the microscope can save it. Scale bars, text and
   label boxes drawn into the image at pure white or black are found and masked
   (only when that grey value stands apart from the image's own intensities and
   the region has a drawn shape: a filled rectangle, thin strokes, or a
   rectangle holding text such as a panel letter); framed insets in a corner
   of the image are ignored like a zone; the certificate notes both.
   Lines of text in any grey (thin strokes of one flat tone on a flat
   background, at least three characters in a row) are ignored like a zone
   too, and objects touching them are left out and counted.
   It removes the instrument databar automatically (from FEI metadata or by detecting
   the dark band, also when rows of text interrupt it). You can also give the pixel size by hand; if it disagrees with the
   metadata, the calibration uncertainty is enlarged.
2. **Detection, then a local 50 % edge per particle**. Polarity (bright or dark
   particles) is decided from the intensity histogram: the side whose tail reaches
   much further from the median (≥ 1.5×) holds the particles; otherwise the minority
   side does. `--polarity` overrides it. Closed interior regions, such as the dark
   cores of shaded particles, are filled. Each particle then gets its own background
   (median of a surrounding ring) and plateau level, so uneven illumination and
   small, blurred particles are not biased. Objects that are not distinguishable from
   background noise or texture are rejected by the Rose criterion
   (contrast / σ_background × √area ≥ 5) and counted in `excluded.undetectable`.
   A grainy substrate can still pass that test, because the grains themselves are
   left out of the background estimate. When the contrasts of the detected objects
   form two clearly separate populations (minimum-error split of log contrast,
   separation d′ ≥ 5, faint group ≥ 10 objects and ≥ 20 % of them), the faint one
   is rejected as background texture and counted in `excluded.background_texture`,
   with a warning (`--no-texture-filter` keeps it). On the 153 expert scans this
   raised the share of measured objects that are real particles from 0.35 to 0.71
   (calibration half) and from 0.63 to 0.72 (held-out half) without losing any
   ([`../validation/segmentation_errors.py`](https://github.com/sircalch/particert/blob/main/validation/segmentation_errors.py)).
   Each contour grows only inside its object's **zone of influence** (the pixels
   nearer to it than to any other detected object). In a crowded, blurred field
   the gaps between particles are brighter than a low edge level, and a contour
   at, say, 20 % would otherwise run from particle to particle out of its window
   and be lost; with zones it stops at the midline to the neighbour, where a
   person tracing touching particles draws it. A contour pressed against its zone
   along more than 80 % of its perimeter is not an edge and is discarded.
3. **Measures the blur from the data**: the contour is swept from 35 % to 65 % of
   the local contrast. For a Gaussian-blurred edge this gives the effective blur σ of
   every particle. It is used to correct the known inward shift of blurred convex
   contours (σ²/R) and is reported as the effective resolution.
4. **Separates touching particles**: exact distance transform, a "neck" test
   between distance maxima and marker-controlled watershed. Elongated single
   particles are not cut.
5. **Or uses your segmentation**: `--masks folder/` takes masks or label images from
   any tool (manual, ImageJ, Cellpose, SAM, a neural network). PartiCert then puts the
   uncertainty certificate on top of them. For dense agglomerates the optional Cellpose
   segmenter does this automatically, with its own validated budget terms (see
   *Dense agglomerates* below).
6. **Uncertainty budget** (GUM-style, combined in quadrature). The coverage factor is
   k = t95(ν_eff) from the Welch–Satterthwaite formula, with ν = images − 1 (or
   particles − 1) for the sampling term and the Type B terms taken as exact; k is never
   below 2. With few images and a dominant sampling term k grows (3 images: up to 4.3).

   The GUM result is then checked by Monte Carlo propagation of the same budget
   (JCGM 101:2008, §8): 20 000 draws combining the bootstrap sampling deviations
   (their empirical shape, not a normal), a normal calibration error and the
   rectangular Type B terms. If mean ± U does not contain the Monte Carlo 95 %
   interval, U is enlarged until it does, and a warning says so
   (`monte_carlo_check` in the certificate).

   | term | what it captures |
   |---|---|
   | `sampling` | cluster bootstrap over images (between-field variability), or over particles if < 3 images |
   | `edge_criterion` | how far the real edge profile departs from the Gaussian edge model |
   | `blur_correction` | ±50 % of the applied blur correction |
   | `particle_splitting` | change of the mean when the watershed cut criterion (neck ratio 0.85 ± 0.10) is stricter or looser |
   | `touching_particles` | change of the mean when the aggregate and fragment filters are stricter or looser |
   | `selection_bias` | size-selective capture by the own segmentation (spike-in test, below) |
   | `small_faint_objects` | only when an image's measured objects hold a separate group that is both fainter (minimum-error split of log contrast, d′ ≥ 3, ≥ 10 % of the objects) and smaller (median area ≤ ½ of the rest): such objects may be small particles or debris that a person would not count. The mean includes them; the difference to the mean without them is the half-width of a rectangular term, and a warning names both means (`--no-small-object-check` turns this off). On the expert scans it fired in 26 of 146; on scans where it fired and the size was badly off, its shift matched the error (e.g. −50 % vs −53 %); held-out certified coverage 31/35 → 32/35, median U +0.4 points; synthetic suite unchanged |
   | `calibration` | pixel-size (magnification) uncertainty, default 2 % |
   | `segmentation` | own segmentation only (not with `--masks`): relative standard uncertainty of how its particles differ from what an expert traces, beyond the modelled terms (merged small particles, missed faint ones, over-splitting, debris). Default 4 %, from method validation on 153 expert-annotated SEM scans: the smallest value giving 95 % coverage on the calibration half; held-out half 34/35. It roughly doubles U on clean synthetic images (≈4.5 → 9 %), where segmentation is unambiguous. Validated on another image type? set `--segmentation-u` from your own comparison (0 removes the term) |
   | `diameter_definition` | ECD vs mean Feret diameter |
   | `border_exclusion` | ±50 % of the Miles–Lantuéjoul correction for particles dropped at the image border (large particles touch it more often; the reported mean is corrected, `--no-border-correction` turns this off) |

7. **Tests its own segmentation for size-selective capture**: clean particles from
   the images are cut out, rescaled to random sizes and pasted back, into
   agglomerates as often as the real foreground lies in agglomerates. The images are
   segmented again and the share of pasted particles recovered at each size gives a
   capture curve p(D) (at least 400 spikes). The difference between the raw mean and
   the capture-weighted (1/p) mean enters the budget as `selection_bias`. When the
   capture ratio p(D90)/p(D10) is beyond 1.5 and its 95 % bootstrap interval excludes
   1, the result is **not certified**: PartiCert states a range for the population
   mean instead and recommends `--masks`. The weighted mean is a diagnostic, not a
   certified correction. Skipped with `--masks`; off with `--no-selection-test`.
   A result is also **not certified** when a budget term cannot be evaluated (for
   example, particles too small to be measured across the whole edge sweep):
   `result.budget_complete` is then false and a warning names the missing term.
   When more than half of the detected foreground area lies in aggregates that
   could not be separated and measured (`unresolved_aggregates` in the certificate),
   most of the material was not measured and the measured particles cannot be shown
   to represent it: the result is **not certified** and no population range is
   stated ("NOT CERTIFIED (mostly unresolved aggregates)"). On real images the usual
   cause is background texture or shading segmented together with the particles,
   which the spike-in test cannot see.
   With fewer than 30 measured particles no certificate is issued at all
   ("NOT CERTIFIED (too few particles)"): the mean is shown, but no interval is
   claimed.
   Parameters outside their valid range and images with NaN/infinite pixels are
   rejected with an error.
8. **Certificate**: `certificate.json` holds the inputs (SHA-256 of every image),
   parameters, results, budget, warnings and a `result_hash`. Re-running on the same
   files gives the same hash. `particles.csv` lists every particle and
   `summary.txt` is the human-readable report.

## Validation (synthetic images with known truth)

The question tested is whether *mean ± U* contains the true mean about 95 % of the time.
Each sample is three 1024² images with lognormal particles, PSF blur, noise and a
random 2 % calibration error. See [`../validation/coverage_test.py`](https://github.com/sircalch/particert/blob/main/validation/coverage_test.py).
40 independent samples per scenario (with 40 samples, 35–40 covered is
consistent with a true 95 %; the earlier 100-sample run of the first five
scenarios gave 94/98/100/95/91 %):

| scenario | particles/sample | PartiCert coverage | mean ± 2·SEM coverage | PartiCert rel. U | bias | z-SD | selection flagged |
|---|---|---|---|---|---|---|---|
| clean, ~20 px particles | 331 | **97.5 %** | 50 % | 4.5 % | +0.1 % | 1.06 | 0 % |
| blurry (PSF σ 2.5 px) | 330 | **100 %** | 60 % | 5.0 % | −0.3 % | 0.88 | 0 % |
| small, ~7 px particles | 581 | **100 %** | 50 % | 14.4 % | −0.1 % | 0.30 | 0 % |
| touching (≤ 20 % overlap) | 1229 | **97.5 %** | 22.5 % | 4.5 % | +0.2 % | 1.01 | 0 % |
| heavily overlapping | 1050 | **92.5 %** | 12.5 % | 5.6 % | +3.1 % | 0.60 | 0 % |
| dark particles (TEM bright field) | 332 | **97.5 %** | 60 % | 4.5 % | +0.1 % | 1.01 | 0 % |
| polydisperse (GSD 1.5) | 412 | **92.5 %** | 82.5 % | 5.2 % | −1.4 % | 1.11 | 0 % |
| noisy, low contrast | 324 | **100 %** | 67.5 % | 7.3 % | +0.5 % | 0.59 | 5 % |
| one image only | 110 | **97.5 %** | 85 % | 5.5 % | +0.1 % | 0.83 | 0 % |
| ten sparse images | 230 | **97.5 %** | 70 % | 4.8 % | +0.6 % | 0.98 | 0 % |

The truth is the mean of the particles actually drawn in the field of view
(the process truth), not the nominal lognormal mean.
These rows test the modelled terms, so they are without the `segmentation`
term (`--segmentation-u 0`). With the default 4 % term, which stands for the
ambiguity of real micrographs and has nothing to cover in clean synthetic
images, every scenario reaches 100 % coverage and the relative U is about 9 %
(16.5 % for 7 px particles); the means are identical.

![Coverage of the true mean by PartiCert's mean ± U and by the usual mean ± 2·SEM](https://raw.githubusercontent.com/sircalch/particert/main/validation/figures/fig1_coverage.png)

The selection test raised a false alarm only in 2 of 40 noisy, low-contrast
samples (median capture ratio 0.74–1.19 across scenarios); a false alarm withholds
the certificate, it never certifies a wrong result.
A z-SD near 1 means the stated uncertainty matches the real error. Below 1 the
statement is conservative, as intended for small particles, which are flagged.

## Validation on real SEM images (expert manual segmentation)

Data: 40 Zeiss SEM images of agglomerated TiO2 with manual masks from BAM
(Rühle, Krumrey & Hodoroaba, *Sci. Rep.* 11:4942, 2021; Zenodo
10.5281/zenodo.4563942, CC BY-NC-ND 4.0, analysed locally and not redistributed).
Script: [`../validation/compare_bam.py`](https://github.com/sircalch/particert/blob/main/validation/compare_bam.py).

| | PartiCert segmentation + selection test | expert masks + PartiCert budget |
|---|---|---|
| particles measured / expert | 1672 / 5581 (901 before zones of influence) | 5382 / 5581 |
| pooled result (expert 178.6 nm) | **not certified** (mostly unresolved aggregates: 50 % of the foreground area not measured); mean of the measured particles 216.2 nm, no interval claimed | 194.8 ± 18.3 nm |
| certified images | **0 of 40** (v0.2.1: 8 certified, 3 of them wrong) | 38 of 40 |
| expert mean inside the stated result, per image | 19 images: no interval claimed; 20 of the 21 stated ranges | 100 % |
| per-particle ECD vs expert (median) | +2.7 % (r = 0.65) | +7.5 % (r = 0.98) |
| dominant source | selection bias | diameter definition |

* **Size-selection bias with PartiCert's own segmentation in dense agglomerates.**
  The particles it accepts are measured well (median +3.4 % vs the expert, the
  same edge offset as below), but it accepts large, cleanly separable particles far
  more often than small ones (in a 20-image audit: 44 % of 300–400 nm particles vs
  4 % of 80–120 nm), so the mean of the captured particles is 27 % above the
  expert's. The spike-in test detects this without the expert's data (capture ratio
  D90/D10 = 3.0 on the 40 images; 2.2 on two separate sets of 20, 95 % intervals
  1.7–2.8) and withholds the certificate. It underestimates how strong the selection
  is (spikes are cleaner than real particles), so the capture-weighted mean is not
  used as a correction, and a stated range can still miss (before the
  unresolved-aggregate rule the pooled range ended 1.6 % above the expert mean).
  Zones of influence (see *How it works*) nearly doubled the particles measured
  (901 → 1672) and brought the mean of the measured particles from +35 % to +21 %
  of the expert's, but 50 % of the detected foreground area still lies in
  aggregates PartiCert could not separate, so it states no interval for the population at all, and no single
  image is certified (v0.2.1 certified 8, and 3 of them missed). For dense
  agglomerates use `--masks` with a better segmentation (e.g. a neural network):
  with the expert's masks the expert mean is inside ± U in every image. The optional
  Cellpose segmenter (see *Dense agglomerates* below) gives certified results
  here with a median error of 9.4 % on the held-out images.
* A visual audit found that the watershed left small convex pieces of large
  particles that passed the shape filter; v0.1.1 excludes them as fragments
  (segments < 15 % of the largest one in the same agglomerate, `--fragment-ratio`).
* With the expert's segmentation, the local 50 % physical edge gives diameters
  **+3.9 % larger** than the manual tracing for isolated particles (median, n = 109).
  This is a systematic edge-definition difference that usual reports do not show.

## Validation on a second, independent expert set (153 SEM scans)

Data: Possart et al., *SEM Nanoparticle Instance Segmentation Reference Data*
(Zenodo 10.5281/zenodo.23770920, CC BY 4.0), expert-verified tier: 153 SEM scans of
varied nanomaterials (from Aversa et al. 2018) with double-annotated, adjudicated
instance masks. PartiCert's own segmentation and full budget were compared with the
mean of the expert instances on every scan, with identical, default settings. Script: [`../validation/expert_masks_compare.py`](https://github.com/sircalch/particert/blob/main/validation/expert_masks_compare.py).

| | result |
|---|---|
| scans analysed | 146 of 153 (7 refused with an error: fewer than 2 measurable particles) |
| certified | 58 (40 %); the rest withheld (reasons overlap: 22 mostly unresolved aggregates, 29 size-selective capture, the others < 30 particles) |
| expert mean inside mean ± U, certified scans (expert masks measured with the same 50 % edge; against the traced outlines see *Edge definition* below) | **61 / 63 = 96.8 %** (median difference −0.2 %, IQR −4.6 … +3.3 %; 58 / 60 before the support-film analysis of 0.9.0, which brought three noisy scans to a certified, covered result; 56 / 58 before the automatic smoothing of 0.7.0); 51 / 58 = 88 % without the `segmentation` term; 53 / 65 = 82 % before the unresolved-aggregate rule |
| particles per scan, own / expert (certified) | median 0.93 |
| matched particles (IoU ≥ 0.5) | 8289; own ECD / expert ECD median 0.86 (−2.3 px) |

![PartiCert's own segmentation vs the expert masks on 153 SEM scans](https://raw.githubusercontent.com/sircalch/particert/main/validation/figures/fig3_expert_set.png)

**This is below the nominal 95 %, and it is the main open limitation.** Before
the unresolved-aggregate rule, 12 certified scans missed the expert mean; 5 of them
were gross errors (−27 to −81 %). Overlays showed the cause: the global threshold
picked up background texture or shading, which attached to the real particles (so
they were excluded as aggregates) or formed large regions of its own, and the small
texture specks left over were measured as particles. The spike-in test cannot see
this (pasted particles are whole). In those scans most of the foreground area was
unmeasured, which is what the rule now tests; it withholds 9 more scans (4 gross
misses, one −19 % miss, and 4 that were correct). The rule was added after looking at
these misses, so this set no longer tests it independently; its threshold is the
plain majority criterion (50 %), not fitted to the data, and it never fires on the
synthetic images. Of the 7 remaining misses, 4 are off by about 10 % with 50–120
particles, 2 by about 20 %, and one by −49 % (texture over-splitting with only 32 %
of the area unresolved).
On such material use `--masks`. The matched particles show that these annotators
traced the outer boundary, about 2 px outside PartiCert's 50 % edge (the BAM
annotators traced 3 % inside it): the size of a particle in an image depends on the
edge definition, which PartiCert states, while a manual tracing does not.

A 3×3 morphological closing before hole filling was also tested. It reduced the
certified misses here (12 → 10) but merged touching particles in the dense BAM
agglomerates and moved that result away from the manual reference, so it was not
adopted.

Known limitations: classical segmentation struggles with dense agglomerates
of irregular particles (use `--masks` with a better segmentation). Heavily overlapping
particles leave a +3 % bias; the `particle_splitting` term brings coverage to 91 %,
slightly below the nominal 95 %. There is no OCR
of burned-in scale bars and no `.dm3/.emd` reader yet. Particles smaller than
about 3× the blur σ are not blur-corrected (a warning is shown).

## Comparison with the standard ImageJ / Fiji workflow

The usual way particle sizes are measured in papers: Fiji 2.x, threshold,
Convert to Mask, Fill Holes, Watershed, Analyze Particles (edge particles
excluded), result reported as mean ± 2·SEM. Two variants: *IJ-default*
(Default threshold) and *IJ-otsu* (Gaussian blur σ = 1 px, Otsu threshold).
Both ran on exactly the images PartiCert was evaluated on, with the same minimum
area. Script: [`../validation/imagej_benchmark.py`](https://github.com/sircalch/particert/blob/main/validation/imagej_benchmark.py).

**Synthetic images (true mean known, 40 samples per scenario).** Median error of
the mean, and how often the stated interval contains the true mean:

| scenario | PartiCert error | PartiCert coverage | IJ-default error | IJ-default coverage | IJ-otsu error | IJ-otsu coverage |
|---|---|---|---|---|---|---|
| clean, ~20 px | 2.0 % | 98 % | 2.1 % | 50 % | 2.0 % | 48 % |
| blurry | 1.7 % | 100 % | 2.4 % | 45 % | 3.0 % | 32 % |
| small, ~7 px | **1.5 %** | 100 % | 14.4 % | 0 % | 11.5 % | 0 % |
| touching | 2.2 % | 98 % | 2.0 % | 28 % | 2.2 % | 22 % |
| heavily overlapping | 2.9 % | 92 % | **1.3 %** | 48 % | 2.1 % | 32 % |
| dark particles (TEM) | 1.7 % | 98 % | 1.7 % | 57 % | 1.8 % | 55 % |
| polydisperse | 2.3 % | 92 % | 2.8 % | 78 % | 2.6 % | 78 % |
| noisy, low contrast | **1.5 %** | 100 % | 54.6 % | 0 % | 1.9 % | 52 % |
| one image | 1.7 % | 98 % | 1.6 % | 88 % | 1.4 % | 88 % |
| ten sparse images | 1.6 % | 98 % | 62.3 % | 0 % | 1.9 % | 72 % |

On clean images the means are equally accurate. PartiCert is much more accurate
for small particles (the 50 % local edge and blur correction remove the
digitisation bias) and never breaks down on noise, and its interval is honest;
the ImageJ interval (mean ± 2·SEM) contains the truth 0–88 % of the time. In
heavily overlapping fields ImageJ's mean is closer (PartiCert excludes more
aggregates, and its wider U accounts for that).

**Real SEM scans (153 expert-verified scans, Possart et al.).** Instance F1 at
IoU ≥ 0.5 against the traced outlines, median: 0.65 (IJ-otsu), 0.47 (IJ-default),
0.67 (PartiCert, default 50 % edge; higher than IJ-otsu on 57 of 146 scans) and
**0.79 (PartiCert with `--edge-level 0.2`, the level the annotator traced; higher
on 85 of 146)**. ImageJ's global threshold has no equivalent setting: lowering
it merges neighbouring particles.
The means of PartiCert and IJ-otsu agree (median difference +0.5 %). Median
processing time per scan: 0.03 s for the ImageJ segmentation alone (plus about
4 s to start Fiji), 0.54 s for PartiCert's full analysis including the bootstrap,
Monte Carlo and spike-in test.

**Reference definition matters.** Both tools measure particles about 12 % smaller
than the expert's traced outlines (median, plain area-equivalent diameter of the
expert masks). The 96.6 % coverage in the previous section uses PartiCert's own
measurement of the expert masks as the reference, i.e. the same 50 % edge;
against the traced outlines as drawn, the default certified intervals contain the
expert mean in only 29 % of scans. The next section explains why and what to do.

## Dense agglomerates: the optional Cellpose segmenter

PartiCert's own segmentation separates touching particles only where a thin
neck joins them; in densely packed powders most particles stay in unresolved
aggregates and the result is not certified (BAM TiO2 above). For such samples
PartiCert can let **Cellpose** (Stringer et al., *Nat. Methods* 2021; BSD-3)
decide which pixels belong to which particle, and then measures every particle
with its own 50 % edge and builds the whole budget:

```bash
pip install "particert[cellpose]"     # Cellpose 3 (cyto3 model, ~25 MB), CPU is enough
```

```python
res = particert.analyze("images_folder/", out_dir="results", segmenter="cellpose")
```

Nothing has to be set by hand: the diameter Cellpose needs is the mean ECD
of the isolated particles PartiCert measures first. Two budget terms cover
the Cellpose segmentation:

| term | basis |
|---|---|
| `particle_splitting` | Cellpose re-run with the diameter 20 % smaller and 20 % larger; spread of the three means (rectangular) |
| `segmentation` | 18 % relative standard uncertainty (`CELLPOSE_U = 0.18`): the smallest value giving 95 % coverage on the calibration half of the validation below |

Validation (193 samples with expert annotation: the 153 expert-verified SEM
scans and the 40 BAM TiO2 images, each split by hash into a calibration and a
held-out half; reference = mean ECD of the expert instances as traced).
Script: [`../validation/cellpose_validate.py`](https://github.com/sircalch/particert/blob/main/validation/cellpose_validate.py).

| set (held-out half) | certified | median \|error\| | median bias | expert mean inside ± U |
|---|---|---|---|---|
| expert SEM scans | 53 | **9.4 %** (own segmentation: 14.5 %, IJ-otsu 15.4 %) | −9.3 % | **94 %** (own segmentation, certified: 43 %) |
| BAM TiO2, dense agglomerates | 20 | **9.4 %** (own segmentation: 22.5 %, not certified) | +8.7 % | **100 %** |

* The intervals are wide (U ≈ 36 % of the mean with k = 2) because Cellpose's
  bias changes sign between the two image types: at the same particle size
  (20–40 px) −9 % on the expert scans and +10 % on BAM (it misses part of the
  faint lower layer of small particles there). A size correction fitted on the
  calibration half improved the expert scans but worsened BAM on the held-out
  half, so none is applied.
* Below a median particle size of 15 px Cellpose undersized particles by 12–22 %;
  the certificate warns there (92 % of such certified samples were still covered).
* Cellpose takes from about 30 s to a few minutes per image on a CPU with two
  threads (three runs per image; small particles are upscaled and slower); 4 of
  the 193 samples yielded fewer than two particles and were rejected with an error.

The same terms are available for masks from any tool on the command line:
`--masks nominal/ --masks-alt smaller/ --masks-alt larger/ --masks-u 0.18
--masks-source "..." --masks-min-px 15` (`--masks-u` and `--masks-min-px` from
your own validation of that tool; without `--masks-u` the certificate warns
that the tool's scatter is not in the budget).

## Edge definition: 50 % edge or manual tracing

Where the edge of a blurred particle "is" is part of the definition of the
measurand. PartiCert's default puts it at half the local contrast: for a blurred
straight edge that contour stays on the true edge whatever the blur, which is why
it is the convention in SEM dimensional metrology. Manual tracing puts it further
out. Measured on all 15 054 expert particles of the 153 scans
([`../validation/edge_level_study.py`](https://github.com/sircalch/particert/blob/main/validation/edge_level_study.py)),
the annotators' outline corresponds to **20 % of the local contrast** (median
0.19, IQR 0.11–0.28), the same for small and large particles. A lower level adds
part of the blur halo (about 0.84 σ of blur per side at 20 %), so a traced size
depends on the microscope's sharpness. The level also varies from scan to scan
(robust SD 0.11): annotators are not consistent.

Two options make this explicit:

* `--edge-level` (default 0.5): the contrast fraction that defines the edge. It
  is written into the measurand of every certificate.
* `--edge-level-u` (default 0): the standard uncertainty of that level, added as
  an `edge_definition` term (half the change of the mean between level ± u, read
  from the edge sweep). Use it when your reference is a method that does not put
  the edge consistently, such as manual tracing.

For results comparable with manual tracing: `--edge-level 0.2 --edge-level-u 0.1`.
Both values were set on one half of the expert scans (split by a hash of the scan
id) and tested on the other
([`../validation/edge_level_validate.py`](https://github.com/sircalch/particert/blob/main/validation/edge_level_validate.py)),
against the plain mean ECD of the traced expert instances:

| half | setting | median error | certified | interval contains the traced mean |
|---|---|---|---|---|
| calibration (68 scans) | 0.5 (default) | −14.8 % | 23 | 7 / 23 = 30 % |
| | 0.2 ± 0 | −0.2 % | 18 | 11 / 18 = 61 % |
| | 0.2 ± 0.1 | −0.2 % | 18 | 17 / 18 = 94 % |
| **validation (85 scans, held out)** | 0.5 (default) | −10.8 % | 35 | 17 / 35 = 49 % |
| | 0.2 ± 0 | +0.1 % | 26 | 21 / 26 = 81 % |
| | **0.2 ± 0.1** | **+0.1 %** | 26 | **26 / 26 = 100 %** |

Pooled over both halves, 43 of 44 certified intervals (98 %) contain the traced
mean; the samples are small (95 % binomial interval for 26/26: 87–100 %). The
level 0.2 removes the bias; the edge-definition term is what makes the interval
honest, because most of the remaining misses happen on scans the annotator traced
at an unusual level (e.g. 0.31–0.45), where PartiCert's segmentation agrees with
the expert almost perfectly (F1 0.93–1.00). Fewer results are certified at 0.2
than at 0.5 (44 vs 58 of the analysed scans). On the held-out half, 62 % of
the scans are within 10 % of the traced mean at 0.2 (44 % at 0.5).

Keep the default 0.5 when you report a size defined by the half-contrast edge
(comparable across microscopes and blur); use 0.2 ± 0.1 when your result must be
comparable with manually traced sizes.

## Beyond SEM: real TEM, fluorescence, DigitalMicrograph files

Nothing in PartiCert was fitted on these data. Each test compares
PartiCert's own segmentation with the same pipeline measuring the expert
annotation (`--masks`), as for the SEM sets above.

| data | sample | certified, expert mean inside mean ± U | median error | median U | not certified |
|---|---|---|---|---|---|
| fluorescence, Hoechst-stained nuclei (BBBC039, 200 fields, CC0) | one field | **172 / 173 (99.4 %)** | −3.0 % | 11.3 % | 24 (mostly < 30 nuclei; 3 fields are empty) |
| HRTEM Au/Ge particles on a thin film (nNPipe, 93 images) | 5 images | **10 / 10** (held-out 4 / 4) | −3.6 % (certified) | 15 % | 9 (mostly the spike-in test finds size-selective capture) |
| HRTEM Pd/C on a textured carbon support (nNPipe, 96 images) | 5 images | **7 / 7** (held-out 4 / 4) | −16 % (certified) | 36 % | 13 (mostly "unresolved aggregates": carbon texture finer than the particles) |

* **Fluorescence**: default settings. The one miss is −15 % with 31 nuclei.
* **HRTEM**: only the smoothing was chosen, on a calibration half of the
  samples (0.5 to 1.0 nm tried): `--sigma` ≈ 0.8 nm in pixels. Smaller values
  pick up shot noise and lattice fringes as particles; at 0.66 nm one sample
  was certified with U = 203 % of the mean. (Up to 0.4.0 the intervals were
  about 31 % of the mean: the `particle_splitting` term then counted objects
  that the texture filter had rejected; fixed in 0.5.0.) On the carbon support
  PartiCert undersized by about a quarter (median −24 %) and never issued a
  certificate up to 0.8.0. The support-film analysis (0.9.0) brings the
  median error to −16 % and certifies 7 of 20 samples, all covered; its
  segmentation term (12 % instead of 4 %) is the smallest value that covers
  every certified support-film result in this validation (the 7 Pd/C, one
  Au/Ge and three noisy SEM samples), so it is not yet tested on held-out
  data. The particles still come out small: the carbon grain is detected
  around them and lowers the edge.
* **AFM**: on simulated height maps (40-nm spheres imaged with an 8-nm tip,
  tilted substrate with line offsets) the mean height is 39.99 nm; the
  lateral ECD (51.6 nm) is widened by the tip, as in real AFM. The same
  data saved as grey, jet, turbo, afmhot or viridis pictures give the same
  ECD within 1 %. Real files (public data, Zenodo): a Bruker Nanoscope file
  of gold nanoparticles on DNA origami (10.5281/zenodo.24320765) is read
  with the same orientation and heights as the authors' own export (slope
  1.011, r = 0.98); PartiCert finds the 56 gold particles (11.7 nm high)
  and leaves the 2-nm origami as substrate. An Asylum `.ibw` file of DNA
  origami (10.5281/zenodo.22933749, 2-nm height) is read correctly and not
  certified (no particles); a Gwyddion `.gwy` file of extracellular
  vesicles (10.5281/zenodo.6452344) gives 683 vesicles, 14 nm high. No set
  of real AFM files with reference sizes was available.
* **DigitalMicrograph**: `.dm3`/`.dm4` are read directly (image and pixel size);
  on the 40 test files of the rosettasciio reader the 29 real-valued images
  agree pixel for pixel and in calibration; complex images, spectra and stacks
  are refused.

Data: Caicedo et al., *Cytometry A* 95, 952 (2019), BBBC039v1 from the Broad
Bioimage Benchmark Collection (Ljosa et al., *Nat. Methods* 9, 637 (2012));
Treder et al., *npj Comput. Mater.* 9 (2023), https://doi.org/10.1038/s41524-022-00949-7, data
https://doi.org/10.5281/zenodo.7024893 (CC BY 4.0). Scripts:
[`bbbc039_compare.py`](https://github.com/sircalch/particert/blob/main/validation/bbbc039_compare.py),
[`tem_nnpipe_compare.py`](https://github.com/sircalch/particert/blob/main/validation/tem_nnpipe_compare.py);
summaries in `validation/results/` (`bbbc039_summary.txt`,
`tem_nnpipe_summary.txt`).

## Install and use

Command line (Rust):

```bash
cargo install particert
particert analyze images_folder/ --out results
particert analyze img1.tif img2.tif --pixel-size-nm 1.95 --polarity dark   # TEM bright field
particert analyze images_folder/ --masks my_masks/ --out results         # your own segmentation
particert analyze images_folder/ --save-masks                             # write label images to check
```

App (browser interface): see [The app](#the-app-no-command-line-needed).

Python:

```bash
pip install particert
```

Prebuilt wheels are available for Windows, Linux (x86_64, aarch64) and macOS (Intel, Apple Silicon), Python ≥ 3.10.

```python
import particert
res = particert.analyze("images_folder/", out_dir="results", save_masks=True)
res = particert.analyze("images_folder/", segmenter="cellpose")  # dense agglomerates; pip install "particert[cellpose]"
print(res.summary)
df = res.particles()                            # pandas DataFrame
particert.report("results", "images_folder/")   # results/report.html: interactive report
particert.certificate_pdf("results")            # results/certificate.pdf: printable certificate
```

**Step-by-step tutorial** (makes its own test images, nothing to download):
[`docs/tutorial.md`](https://github.com/sircalch/particert/blob/main/particert/docs/tutorial.md).

## How to cite

A preprint is in preparation. Until then, please cite the software:

> Monreal Hernández, A. (2026). *PartiCert: SEM/TEM nanoparticle sizing with an
> automatic uncertainty budget* (v0.15.0) [Computer software]. Zenodo.
> https://doi.org/10.5281/zenodo.25140351

The DOI above always resolves to the latest version; version 0.1.0 specifically is
https://doi.org/10.5281/zenodo.25140352, version 0.2.0 is https://doi.org/10.5281/zenodo.25144013,
version 0.3.0 is https://doi.org/10.5281/zenodo.25216974, version 0.4.0 is
https://doi.org/10.5281/zenodo.25221065, version 0.5.0 is
https://doi.org/10.5281/zenodo.25256460, version 0.5.1 is
https://doi.org/10.5281/zenodo.25263262, version 0.6.0 is
https://doi.org/10.5281/zenodo.25265357, version 0.7.0 is
https://doi.org/10.5281/zenodo.25267230, version 0.8.0 is
https://doi.org/10.5281/zenodo.25284699, version 0.9.0 is
https://doi.org/10.5281/zenodo.25311583, version 0.9.1 is
https://doi.org/10.5281/zenodo.25354813, version 0.10.0 is
https://doi.org/10.5281/zenodo.25408005, version 0.11.0 is
https://doi.org/10.5281/zenodo.25465449, version 0.12.0 is
https://doi.org/10.5281/zenodo.25616948, version 0.13.0 is
https://doi.org/10.5281/zenodo.25734617, version 0.13.1 is
https://doi.org/10.5281/zenodo.25736394, version 0.14.0 is
https://doi.org/10.5281/zenodo.25776830 and version 0.15.0 is
https://doi.org/10.5281/zenodo.25818001.

## License

MIT © Andrés Monreal Hernández

### Images the built-in models learned from

The two small models of the one-click tool (which outline to keep, and what is
background) hold only fitted numbers; no image is included or redistributed. They
were fitted on these public annotated sets, with thanks to their authors:

* EMPS, B. Yildirim and J. M. Cole, *J. Chem. Inf. Model.* 2021,
  doi:10.1021/acs.jcim.0c01455 (repository github.com/by256/emps, MIT licence; the
  images come from figures of published articles).
* AFM Image Dataset: Synthetic and Real, Labeled and Unlabeled, R. Millan-Solsona,
  Zenodo record 17037230, CC BY 4.0.
* BBBC038v1 (2018 Data Science Bowl), Broad Bioimage Benchmark Collection, CC0;
  J. C. Caicedo et al., *Nature Methods* 2019, doi:10.1038/s41592-019-0612-7.

Real nanorods and nanocrystals were measured on images shared, also under CC BY
4.0, by A. Sánchez-Iglesias, K. Jenkinson, S. Bals and L. M. Liz-Marzán (Zenodo
record 5720202) and by M. Gomes Ferreira and D. Baranov (Zenodo record 14911318).
