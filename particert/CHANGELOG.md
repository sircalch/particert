# Changelog

## Unreleased

- Clicks are faster, with the same results. Measuring from scratch takes about a
  third of the time, and adding a click to an image no longer measures the
  earlier ones again: the sixth click with Cellpose went from 2.5-17 s of
  processor time to 0.2-1.1 s (`validation/results/click_speed.txt`). The first
  Cellpose run on an image takes as long as before.
- The information strip inside an image is now a border for Cellpose clicks,
  grains, lines and the threshold too, not only for classic one-click areas.
  Lines that end on it are not in the mean; the threshold no longer counts the
  strip, its letters or the objects it cuts off. On SEM images, objects cut off
  by the strip were measured in 16 of 20 Cellpose clicks, now in 1, and in 117
  of 161 lines, now in 27; whole objects came out right as often as before.
- The automatic threshold is taken without the strip, and a note says when most
  of what a level takes looks like noise or texture. On 30 SEM images not used
  to set it, 3 % of the objects were right in images with the note and 74 % in
  the others.
- One click on a noisy image no longer returns an outline that is only grain:
  its contrast must be clear of what the same shape gives at random places, and
  it must be more than a few grains wide, unless it is plainly unlike the pixels
  around it. On 56 HRTEM images not used to set it, background clicks that
  returned something fell from 70 to 14 of 224 (Au/Ge 0 of 80, Pd/C on carbon 14
  of 144), wrong outlines from 97 to 45, and none of the 100 right ones was lost.
  Dots 4 px wide in very strong noise are refused a little more often (17 of 36
  synthetic ones, before 14).
- On noisy images PartiCert also works out whether the particles are dark or
  light, and a click no longer returns a patch of the support of the opposite
  tone, or the whole support. With new clicks on those 56 images, background
  clicks that returned something fell from 54 to 28 of 672 (Pd/C 25 of 432, Au/Ge
  3 of 240); no right outline was lost.
- One click on a scale bar, a letter or a label drawn on the image is no longer
  measured as a particle; a lone shape that looks like a letter is marked to be
  checked. On 19 published micrographs not used to set it, clicks on such marks
  that were measured fell from 91 to 21 of 131, and without a mark from 35 to 2;
  with Cellpose, from 82 to 22 and from 23 to 0. The same particles were right.
  In 12498 clicks inside annotated particles one was wrongly refused, joined to a
  letter printed on it.
- The threshold no longer counts them either, and says how many it left out. On
  those images, from 105 to 22; none of the 242 particles was lost.
- Cellpose clicks: a region that may be the gap between touching particles is
  marked to be checked, with a note. On 178 SEM and TEM images 31 of 1068 clicks
  on the background returned something, now 6 of them without a mark (before 8).
- Cellpose clicks: when the click is at the edge of the outline returned, or
  outside it, the object is marked to be checked: a small particle partly hidden
  by another may have been joined to it. On 102 images not used to set it, wrong
  outlines without a mark went from 14 to 11 of 44, and 9 of 442 right ones got
  a mark they did not need.
- Cellpose clicks: two or more clicks inside one Cellpose object now divide it
  between them; before, only the first was measured, as the whole object. On 106
  images not used to set it, 356 of 482 such particles were right (before 79),
  and no wrong one was left without a mark (before 45). Two clicks far apart on
  the same particle can now be taken for two, always marked: click once.
- **Fixed:** a Cellpose click could stop with an error when the classic method
  outlined a single pixel there.
- **Fixed:** in the app, a file that cannot be used (wrong type, too many
  images) could cut the connection instead of showing the reason.

## 0.15.0 (2026-12-30)

- One click on a group of touching particles now measures the clicked one when
  it can be told from the others, also when it is much smaller than the group:
  the group is divided in five ways and at several sizes, and a piece is used
  only if two ways agree. It is always marked to be checked; on public images 50
  of 69 such pieces were right, and 43 of 45 on SEM nanoparticles (annotation
  shrunk 1.5 px, because it is drawn outside the visible edge). Otherwise the
  group stays whole and marked. Clicking each particle still works as before.
- Several touching particles outlined as one are marked much more often: an
  outline with two or more notches deeper than 6 % of its diameter is taken for
  a group. Before, compact groups (three or four spheres) passed without a mark.
- One-click areas mark a "blurred edge" when the diameter changes by more than
  18 % depending on where on the edge it is taken, and suggest the outer edge if
  the halo is part of the particle. On public images not used to set it, it
  marks 25 of 59 wrong outlines that had no mark, and 51 of 679 right ones.
- One-click areas recognise a white information strip that crosses the image
  (not only a bar at the bottom) and treat it as a border: particles cut off by
  it are left out, with the reason, instead of being measured as if whole.

## 0.14.0 (2026-12-29)

- One-click areas no longer refuse, or outline only a zone of, particles with
  zones of different grey level (diffraction contrast in metal nanorods), and
  large particles (longer than about 280 px) are no longer taken for background.
- Small crystals packed in an array or on an uneven background: when no outline
  closes, a second attempt is made. If the edge found is blurred the result is
  marked to be checked.
- The width of rods is the mean of their middle part, so it no longer depends on
  how round the ends are.
- Two clicks that end in the same outline are counted once.

## 0.13.1 (2026-12-28)

- **Fixed (introduced in 0.13.0):** one-click areas took long ovals (about twice
  as long as wide, or more) for rods and gave their width 13 to 18 % too small.
  Diameter, area and length were right. Ovals are now told from rods; their
  width is within 3 % on synthetic images.
- One-click areas name the shape much better on noisy images: the outline is
  compared as a whole with ideal shapes. Before, moderate noise turned most
  triangles and many squares into "irregular". New name: "rectangle".
- A particle with a fainter shell, of which only the core was outlined, now says
  so (outline the whole with the oval or with points). Shells thinner than about 6 px are not seen.
- On very noisy images, an object outlined as round that does not look round
  (corners cut) is now marked to be checked.
- One-click areas are somewhat faster; the results are the same.

## 0.13.0 (2026-12-28)

If you measured lines or one-click areas by hand with 0.12.0, measure again: the
stated uncertainty was too small, and rod widths came out too large.

### Fixed: wrong values or uncertainties in 0.12.0

- The uncertainty of one-click areas without Cellpose was too small (it
  covered the annotated value in 39 % of 151 images). An outline term of 7 % is
  added; with a correct outline it covers 95 %. It cannot cover a wrong outline,
  so check it on the image. With Cellpose the coverage measured was 94 %.
- Snapped lines carry the same 7 % outline term as one-click areas; without it
  the stated uncertainty covered the reference in far fewer than 95 % of images.
- One-click areas, rods: the width came out 8 % too large on clean images and
  up to 50 % on noisy ones; now within 1.5 % up to moderate noise, on synthetic
  rods (`validation/results/shape_click.txt`).
  Each shape now also has the expanded uncertainty of its mean length and width
  (`shapes` in the certificate, shown for rods in the app and in the report).
- Points tool: a path or polygon drawn with many close points came out too long
  (up to 25 %) with a small uncertainty. The uncertainty now includes that
  lengthening, and the app suggests fewer points
  (`validation/results/points_coverage.txt`).

### More right, fewer false objects

- The line tool stops inside the object far less often: each end is now looked
  for near where it was drawn, with its own object and background levels, so
  shading or texture no longer pulls it inwards. Lines within 10 % of the
  annotated width: SEM 50 to 80 %, cells 62 to 74 %, bacteria 11 to 22 %
  (still poor), simple shapes 100 %. A line whose end is found far from the
  drawn one is left out.
- One-click areas without Cellpose are right more often: for a separate object,
  other candidate outlines are compared and a clearly different one is taken
  when it looks more like a particle (`particert.chooser`). On separate
  particles not used to train it: SEM 53 to 68 %, cells 75 to 79 %; on other
  banks 1 to 3 points. About 0.1 s more per object.
- A click on the background returns an object far less often without Cellpose:
  a small model (`particert.background`) looks at the outline it found (edge,
  contrast, shape) and leaves it out. On clean images held out from its
  training, 15 % to 3 % of background clicks returned something, and about 1 %
  of correct outlines were lost. On very noisy images (grainy HRTEM) it could
  not tell faint particles from noise, so there it removes nothing and marks
  the object to be checked.
- One-click areas: an outline that barely differs from its surroundings is left
  out (about a quarter of the clicks on background), and a faint one is marked
  to be checked.

### Limits, said where you read them

- The line tool says "soft edges" when the width depends a lot on where on the
  edge it is taken (dome-shaped objects, bacteria in AFM, came out 14 % short),
  and the app now lets you choose the outer edge for lines too, not only for
  areas (`validation/results/soft_edges.txt`).
- Line certificates say how often a line without a note was wrong in validation,
  and the page warns when a circle comes from a short arc (under 60 degrees).
- One-click areas without Cellpose now say how often an unmarked outline was
  wrong on annotated images (about 1 in 7).
- The measuring page shows its notes and errors in Spanish, like the rest of the
  page (they came out in English); certificate and report stay in English.

### Certificates and documentation

- Certificates of the line, area, threshold, grain and points tools now carry
  `version` and `schema_version` 1.0 and have JSON schemas. What stays the same
  between versions is written in `docs/stability.md` and checked by tests.
- README: credits and licences of the image sets the built-in models learned from.

## 0.12.0 (2026-12-24)

- **Points you place yourself** (app: *Puntos*; Python:
  `particert.points.measure_points`): distance, length along a curve, radius
  and diameter from points on a rim or arc, angle, polygon area and perimeter.
  Nothing is snapped; a magnifier helps to place each point, which can be
  dragged. Each value is given in pixels and in units with its uncertainty
  (point placement and pixel size), and saved as CSV. A marked distance can be
  used as the scale (scale bar or ruler of ticks, in nm, µm or mm).
- **One scale for every mode** (manual mode, step 1): type what the bar is
  worth and drag along it; a solid bar is found to the pixel, on a ruler of
  ticks the drawn ends are kept. Its uncertainty now also enters lines and
  areas. A missing, short, tilted or file-contradicting scale is flagged.
- ImageJ-like tools on the manual page: oval, tilted ellipse and freehand
  outlines; threshold (Otsu or a slider) with particle analysis: smallest and
  largest area, circularity, edge exclusion, hole filling, watershed. The mean
  size carries the sensitivity to the threshold level as an uncertainty term.
- New grain mode for grains that touch with no background (films, ceramics,
  metals): watershed on gradient plus grooves, Cellpose as a second opinion
  that flags doubtful grains. Never certified. The grain kept is the estimate that
  agrees most with the others (validated on three materials).
- Lines: objects lit from one side (cylinders in SEM) are now measured instead
  of rejected.
- Manual areas with Cellpose: the boundary is put pixel by pixel at the chosen
  edge level (Cellpose draws 1-3 px wide); rods and other bodies that Cellpose
  cuts where nothing separates them are kept whole; a click on background no
  longer returns a neighbouring piece.
- Manual areas can use Cellpose (`pip install particert[cellpose]`): one click
  per particle also inside clusters, with a segmentation term in the budget
  that grows when Cellpose and the classic outline disagree.
- Fixed (found by benchmarking against expert masks,
  `validation/manual_benchmark.py`): lines on textured or bright-rimmed
  particles stopped at inner detail and read far too short; an edge pair far
  from the drawn ends is now left out instead of reported.
- Outlines with deep notches (probably a cluster taken as one particle) are
  marked in orange to be reviewed.
- Fixed: two clicks on overlapping particles gave one merged object (+37 % in
  the diameter); they are now cut at the narrowing.
- Fixed: touching objects that were not clicked could inflate the uncertainty
  of the clicked ones (U of 14 nm instead of under 5 nm on a real SEM image).
- **Touching objects are separated** by clicking on each one.
- **Choice of edge**: half height (standard) or the outer edge, which includes
  the faint ramp around the object; the image shows outline, axes and size.
- Fixed: a group with one object cut by the image border lost all of them.
- Fixed on real micrographs: clicks on a noisy background no longer return an
  object; an SEM black data bar no longer makes the outline leak to the border;
  cubes are no longer named spheres.
- `scipy` is declared in the `gui` and `report` extras (manual mode needs it).
- **Scale calibration from the scale bar** (app: *Calibrar con la barra de
  escala*): trace the bar, type what it is worth; the ends are snapped.
- **Shape of each clicked object**: sphere, cube, rod (length and diameter),
  triangle, faceted, oval, star/branched or irregular, and what is inside
  (hollow centre or core: inner diameter and wall). Objects under 10 px are
  not classified.
- **Rounded objects on grainy or textured images** are outlined along rays
  from the click.
- **Areas with one click** (app: *Medir a mano* → *Área*; Python:
  `particert.manual.measure_areas`): click inside an object and it is
  outlined up to the edge, holes filled: area, equivalent circle diameter and
  Feret max/min, with the same uncertainty budget and report. Synthetic
  shapes (`validation/areas_study.py`): diameter within 1 % on average from
  40 px up, -1 to -3 % at 10-20 px. Objects that touch are outlined together.
- **Measure by hand** (app: *Medir a mano / Manual*; Python:
  `particert.manual.measure_lines`): for anything the automatic modes do not
  cover (thickness, pores, rods, plates, grains). Draw a line across it; the
  ends are snapped to the edge (50 % of the local contrast) and, for widths,
  the direction is corrected. The mean gets an uncertainty budget (sampling,
  pixel size, edge definition, repeatability), a report, CSV and JSON.
  Fewer than 30 lines are not certified; lines with no clear edge are left
  out. Synthetic check with clicks off by 2.5 px and up to 12 degrees
  (`validation/manual_study.py`): scatter of single lines drops from 6-43 %
  to 0.1-2.4 %. With lines overshooting the object by up to two widths per
  end, the mean stays within 1.2 % (clicks alone: 3 times the true width).

## 0.11.0 (2026-12-20)

### New

- **Cellpose in the app**: a "Densely agglomerated particles (Cellpose)"
  check box (English/Spanish) shown when Cellpose is installed; preview,
  measurement and zones work with it. Not in the standalone executables.
- External masks (`--masks`) now work with an analysis region ("measure
  only here" zone, figure panels): a mask of the whole image is cut to the
  region. Cellpose segments only the region.
- The report and PDF name the tool that segmented the particles (for
  Cellpose: model and diameter) instead of "supplied by the user".
- **Uncertainty of shape measurands**: mean rod length, width and aspect
  ratio and mean edge length of squares, triangles and hexagons get an
  expanded uncertainty (`particert.shape.summarize(rows, certificate)`,
  shown in the report), validated on synthetic particles
  (`validation/shape_study.py`).
- **Fibre mode** (`--fibres`, `analyze(..., fibres=True)`, app: *Fibres*):
  mean diameter of fibre pieces between crossings for electrospun mats,
  nanowires and filaments. Centrelines from multi-scale ridges (Hessian),
  diameter from cross profiles at 50 % of the local contrast with a
  box-Gaussian blur correction (blur estimated from the pieces' edge
  profiles); side-by-side pairs (upper Tukey fence) and pieces narrower
  than the blur are left out and counted. Budget: sampling, calibration,
  edge definition, blur correction, side-by-side fibres. Own report,
  PDF, app preview, traffic light, `fibres.csv` and
  `schema/fibre_certificate.schema.json`. Synthetic validation
  (`validation/fibre_study.py`): mean within -5 to +5 % of the truth for
  4-18 px fibres, U covering it in 16/16 mats. Not certified when the
  measured pieces cover less than 3 % of the fibre-coloured area (bundles,
  films, particles or texture instead of separate fibres). Tried on 10
  open-licence web micrographs of fibres and wires (Wikimedia Commons):
  separate-fibre mats measured with plausible overlays; a bundle of
  unresolved silver nanowires and a single thick spiky wire not certified;
  mats with a median below 3 px not certified.
- Particle runs that may be on a fibre mat (mostly unresolved aggregates,
  and at least 8 % of the foreground covered by measurable fibre pieces)
  say so as a hint and point to the fibre mode
  (`unresolved_aggregates.fibre_like`, `fibre_cover`). Checked on 35
  agglomerated particle images (BAM TiO2, nNPipe Pd/C and Au/Ge, BBBC039):
  one false hint (a Pd/C image at 10 %); the electrospun mat tried was at
  11 %.
- **Colour marks** drawn on a grey micrograph (frames, arrows, boxes) are
  filled and left out like other annotations.
- **"Can I trust this result?"** (`particert.trust`): a traffic light in
  plain language (EN/ES) over eight checks the analysis already makes, with
  what to do for each amber or red point; first thing in the report, the
  PDF and the app's result card.
- Shape classes account for the pixel grid: each ideal point moves with the
  particle size in pixels (fitted per class on synthetic particles), so
  small discs are no longer "irregular"; below 12 px the shape is
  "unresolved" (too small to tell).
- **Zone check**: when an image is measured only inside a drawn region, the
  whole image is measured again (same ignored zones and corrections) and the
  particles outside the region are compared with those inside (Welch
  difference of means). Verdict in the certificate (`zone_check`, schema
  updated), the report's checks table, the PDF and the app: consistent,
  differs slightly (within U), selective (warning: the result describes the
  region, not the image) or not checked (fewer than 10 particles outside).
  Off with `--no-zone-check` / `zone_check=False`.

### Fixed

- Thin rods were cut in pieces by the neck test (ridge dips of 1 px) and
  rows of rods could be discarded as text; both fixed for convex elongated
  objects. Round-particle results are unchanged on synthetic sets and
  essentially unchanged on the expert and BAM sets.
- Rod width: the minimum Feret overstated tilted rods by ~0.9 px (fixed
  1 px digitisation correction); straight hull edges now use the lattice
  spacing. Rod width in the shape summary now comes from the area and the
  length, which averages out edge noise (thin blurred rods: +15 % -> +4 %).

## 0.10.0 (2026-12-18)

### New

- **Optional Cellpose segmenter for dense agglomerates.**
  `particert.analyze(..., segmenter="cellpose")` (extra
  `pip install "particert[cellpose]"`, Cellpose 3 cyto3, CPU): Cellpose
  separates the particles, PartiCert measures each with its own 50 % edge
  and builds the budget. The diameter comes from PartiCert's isolated
  particles; Cellpose re-run at the diameter x0.8 and x1.2 gives the
  `particle_splitting` term, and a validated `segmentation` term of 18 %
  covers the rest. Validation on 193 expert-annotated samples (held-out
  half): median error 9.4 % on the expert SEM scans (own segmentation
  14.5 %) and 9.4 % on the BAM TiO2 agglomerates (own segmentation 22.5 %,
  not certified); expert mean inside ± U in 94 % and 100 %.
  `validation/cellpose_validate.py`.
- **Budget terms for any external segmentation**: `--masks-alt` (the same
  tool at other settings, repeatable) adds `particle_splitting`,
  `--masks-u` a relative `segmentation` term from the tool's validation,
  `--masks-source` describes the tool in the certificate, and
  `--masks-min-px` warns when the median particle is smaller than the tool
  was validated for. Without `--masks-u` the certificate warns that the
  tool's scatter is not in the budget.
- Python: `collect_paths()`; `analyze(segmenter=...)`.
- ImageJ benchmark on real data (BAM, nNPipe, BBBC039):
  `validation/imagej_benchmark_real.py`.

## 0.9.1 (2026-12-17)

### New

- **Text is never measured as a particle.** Lines of letters and numbers
  burned into the image (instrument data bars, scale-bar labels, axis
  labels and annotations in figures) are found as rows of thin strokes of
  one flat tone on a flat background and ignored like a zone; objects
  touching them are left out and counted, and the certificate notes it.
  Checked on the four validation sets: no text found over the particles
  (BAM TiO2, expert SEM, nNPipe, BBBC039).
- **Composite figures are not certified.** An image with white or black
  gutters running across it holds several panels, which may have different
  scales: the statement says "NOT CERTIFIED (composite figure)" and asks to
  split it into panels.
- **Two size populations are not certified.** If the measured sizes fall
  in two groups at least 8 times apart, each holding 10-90 % of the summed
  sizes (one large particle with small specks of dust or texture,
  particles and debris), one mean describes neither: "NOT CERTIFIED (two
  size populations)", with a hint to raise the minimum area or select a
  region. Largest gaps per image in the validation sets: 5.0 (expert SEM),
  2.7 (BAM, BBBC039); nNPipe up to 10.6 but only from 1-2 objects among
  about 3000, which the share condition leaves alone.
- A composite figure that yields no measurable particle now says so in
  the error, with the hint to split it.

### Fixed

- Dark data bars interrupted by rows of text (JPEG exports) were cut only
  below the last text row; the whole bar is now removed.

## 0.9.0 (2026-12-16)

### New

- **Small particles on a grainy support film** (HRTEM on carbon, noisy SEM).
  - Support flattened (block medians with the particles masked out) and
    detection beyond the support's noise (median ± 4 robust SD).
  - Used automatically on noisy images (contrast/noise below 8) that the
    ordinary analysis leaves mostly in unresolved aggregates, and kept only
    if it resolves them; `--support` forces it, `--no-auto-support` turns
    it off (Python: `support=`, `auto_support=`).
  - New budget term `support_threshold` (threshold at 3 / 4 / 5 SD) and a
    segmentation term of 12 % for this analysis.
  - nNPipe Pd/C on carbon: 7 of 20 samples certified, all covered (none
    before); median error −16 % (was −24 %). Expert SEM set 61/63 covered
    (was 58/60); Au/Ge 10/10 (was 9/9). BAM and BBBC039 unchanged.
- **Journal figures**: label boxes (a white or black rectangle holding the
  panel letter) are masked whole, also in images with bright, nearly
  saturated particles; a zoomed inset framed by a line in a corner of the
  image is ignored like a zone (it has its own scale). Tested on a 4-panel
  SEM figure of ZnO from Wikimedia Commons.
- **App**: the detection preview steps through all the images (arrows), so
  manual corrections can be made on every image, not only the first.
- **AFM, real files**: tested on public Bruker, Asylum and Gwyddion files.
  On native height data the background-texture split is applied only if it
  keeps at least 30 objects (all objects already stand above the substrate
  roughness).

## 0.8.0 (2026-12-16)

### New

- **AFM support.**
  - Native height files read directly, with scan size and calibrated
    heights: Gwyddion `.gwy`, Igor binary wave `.ibw` (Asylum/Oxford
    Instruments), Bruker/Veeco Nanoscope `.spm`, `.000`, `.001`, …
  - Levelling: plane and scan-line offsets fitted to the substrate with the
    particles masked out (three passes).
  - Detection above the substrate roughness (median + 4 robust SD).
  - Particle height (maximum above the local substrate) in
    `particles.csv` (`height_nm`), the certificate (`afm_height`), the
    summary and the report.
  - AFM pictures: app preset *AFM* / `--afm` / `afm=True`; colour maps
    (jet, turbo, afmhot, viridis) are converted to their colour-scale
    position.
  Results for SEM/TEM/light images are unchanged.

## 0.7.0 (2026-12-16)

### New

- **Add a particle by hand** (app tool *Add*, regions file `"add": [[x, y, r]]`):
  a rough circle around a missed particle; its edge is found by the usual
  local edge search.
- **Images as found in papers and from any instrument**:
  - white information panels with text and frame lines at the bottom are
    removed (dark data bars were already);
  - uniform white or black page margins around the micrograph are trimmed
    (recorded as an automatic analysis region);
  - densely packed particles covering most of the image: when the phase
    chosen as particles forms one connected network across the image and
    the other phase is many separate objects, the polarity is flipped;
  - automatic smoothing: when contrast/noise after the default smoothing
    is below 6 (grainy support film, JPEG), sigma is raised to 2–4 px until
    it reaches 8, capped at a quarter of the typical particle radius. An
    explicit `--sigma` turns this off.
  BBBC039, BAM TiO2 and nNPipe HRTEM results are unchanged; on the expert
  SEM set two more scans become certified and covered (58/60, was 56/58)
  and one scan that failed now gives a result.

## 0.6.0 (2026-12-16)

### New

- **Analysis regions and ignored zones** (`--regions file.json`, Python
  `regions_file=`, app *Zones…*): measure only part of an image, or ignore
  rectangles (labels, support film, damaged areas); objects touching an
  ignored zone are dropped and counted. The region is recorded in the
  certificate; without regions results are unchanged.
- **Figures with several panels**: the app finds the panels of a composite
  figure (uniform gutters) and makes each its own image, with its own scale
  (*Scale…*, stored per image as `pixel_size_nm` in the regions file).
- **Corrections by hand** in the detection preview: Remove, Cut and Join,
  with Undo; applied by the engine (also to the alternative segmentations of
  the splitting term) and recorded in the certificate.
- **Shape** in the report: class (round, square/cube, triangle, hexagon,
  rod, irregular), edge length of faceted particles, aspect ratio, roundness;
  the histogram can show ECD, edge length, Feret max/min or aspect ratio.

## 0.5.1 (2026-12-15)

### New

- **JPEG, PNG, BMP, GIF and WebP images** are read (command line, Python and
  app). They carry no pixel size; JPEG gets a note that compression can move
  edges. Grey images saved as RGB are read as one channel; 16-bit PNG keeps
  its 16 bits. A PNG gives exactly the result of the same image as TIFF.
- **Burned-in annotations are masked**: a scale bar, text or label box drawn
  into the image at pure white or black (typical of exported JPEGs) was taken
  for particles and could shift the intensity levels of the whole image (one
  scale bar left 9 of 160 particles). Masked only when that grey value stands
  apart from the image's own intensities and the region is a filled rectangle
  or thin strokes; noted in the certificate. No validation image is affected
  (all real-data results unchanged).
- **App: scale from the scale bar.** For images without a stored scale, draw a
  line along the scale bar (with zoom; it snaps to horizontal) and type its
  length; the pixel size and its uncertainty (at least 2 %, more for short
  bars) are filled in.
- **App on Windows: no console window**, an icon and version details; the app
  stops by itself a few minutes after its browser tab is closed.

## 0.5.0 (2026-12-15)

### New

- **The PartiCert app**: a page in the web browser for people who do not use
  the command line (`particert-gui`, or the standalone executables attached
  to each GitHub release, which need no Python). Drop TIFF or DM images or
  whole folders, check the scale read from the files, choose a preset (SEM /
  TEM, high-resolution TEM, fluorescence), preview what is detected with the
  outlines over the image, then measure: certified result, interactive
  report, PDF certificate, CSV and JSON, all as downloads. English and
  Spanish. Runs only on the local computer (server on 127.0.0.1 with a
  per-session token).
- `particert.report()` now shows `.dm3` / `.dm4` images and crops exactly as
  the analysis does (images are read by the analysis's own reader).
- Python: `particert._core.load_image()` exposes that reader.

### Changes that affect results

- **Particle-splitting term no longer inflated by background texture.** The
  splitting sensitivity re-segments each image with a stricter and a looser
  neck criterion; those re-segmentations kept the objects that the nominal
  analysis had rejected as background texture, so on textured images the
  three means differed for a reason that has nothing to do with splitting.
  The same Rose and texture filters now apply to all three. On high-resolution
  TEM of Au particles (nNPipe) the median expanded uncertainty falls from
  31 % to 12 % of the mean, and the certified intervals still contain the
  expert mean in 9 / 9 samples (held-out 3 / 3). Unchanged: golden
  certificates, SEM expert set (56 / 58), BAM, fluorescence (172 / 173).

### Faster, same results

- About twice as fast on large images (TEM 2048 x 2048 at sigma 10: 16 s ->
  8 s for five images), with certificates and particle tables identical bit
  for bit: vectorized blur, cheaper local contours, parallel distance
  transform, integer-keyed watershed queue, and spike-in contours only near
  the spikes. `PARTICERT_PROFILE=1` prints the time per stage.

## 0.4.0 (2026-12-14)

### New

- **Gatan DigitalMicrograph files** (`.dm3`, `.dm4`) are read directly: the
  image and its pixel size from the DigitalMicrograph calibration; folders are
  searched for them too. Checked against the rosettasciio reader on its 40
  test files: the 29 real-valued images agree pixel for pixel and in
  calibration; complex images, spectra and stacks are refused with a message.

### Changes that affect results

- **A few extreme objects no longer hide the particles.** When a saturated
  cluster or a charging spot pulled the global threshold above every ordinary
  particle (fewer than 5 objects found), the analysis failed. The threshold is
  now estimated again without them, and the background-texture filter is
  skipped on such images; both are noted in the certificate. Only images that
  previously found fewer than 5 objects can change: the golden certificates,
  BAM and the certified SEM expert results are unchanged.

### Validation beyond SEM

- Fluorescence microscopy (BBBC039, 200 fields of stained nuclei, default
  settings): certified intervals contain the expert mean in 172 / 173 fields.
- High-resolution TEM (nNPipe): Au particles on a thin film, 9 / 9 certified
  intervals contain the expert mean with `--sigma` about 0.8 nm; Pd on a
  textured carbon support is undersized by about a quarter and never
  certified.
- README section *Beyond SEM*; tutorial notes for HRTEM and light microscopy.

## 0.3.0 (2026-12-14)

### Changes that affect results

- **New `segmentation` uncertainty term (default 4 %).** With PartiCert's own
  segmentation the budget now includes the scatter against expert annotation
  that the modelled terms do not explain (method validation on 153
  expert-annotated SEM scans). Expanded uncertainties are wider than in 0.2.1:
  about 13 % instead of 10 % (median) on the expert scans, about 9 % instead of
  4.5 % on clean synthetic images. Set `--segmentation-u` from your own
  validation; `0` removes the term. Not applied with `--masks`.
- **Background texture rejection.** When the contrasts of the detected objects
  form two clearly separate populations, the faint one is rejected as substrate
  texture (`excluded.background_texture`, `--no-texture-filter`).
- **Zones of influence.** Local contours grow only inside their object's zone,
  so a low edge level no longer runs from particle to particle in crowded
  fields.
- **Small faint objects term.** A separate group of small, low-contrast objects
  among the measured particles is kept, flagged in the warnings, and its effect
  on the mean is added to the budget (`small_faint_objects`,
  `--no-small-object-check`).
- **Rose detectability criterion**, hole filling of shaded particles, automatic
  polarity, and a minimum of 30 particles for a certificate.
- **Border-exclusion correction** (Miles–Lantuéjoul) applied to the mean, with
  its own term.
- **Certificate withheld** when most of the detected foreground lies in
  aggregates that could not be measured, or when the spike-in test finds
  size-selective capture.

### New options

- `--edge-level` / `--edge-level-u`: place the edge at another fraction of the
  local contrast (e.g. `0.2 ± 0.1` to match manual tracing) with an
  `edge_definition` term.
- `--segmentation-u`, `--no-texture-filter`, `--no-small-object-check`.

### Reports

- Formal HTML measurement report and PDF certificate from Python
  (`particert.report()`, `particert.certificate_pdf()`); tutorial in
  `docs/tutorial.md`.
- Monte Carlo (JCGM 101) check of the GUM interval in the certificate.

### Validation

- Expert scans (153, Possart et al.): certified intervals contain the expert
  mean in 56 / 58 scans (held-out half 34 / 35); at `--edge-level 0.2
  --edge-level-u 0.1`, 43 / 44 against the traced outlines.
- Benchmark against the standard ImageJ / Fiji workflow.
- Rejected approaches are recorded (`validation/results/snr_rule_rejected.txt`).

### Engineering

- CI on Linux, Windows and macOS; golden certificate tests; JSON schema for the
  certificate (now lists every budget term); fuzz and property tests; pyo3
  security update; analysis split into modules.
