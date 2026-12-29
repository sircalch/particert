# PartiCert: what 1.0 has to meet

1.0 is released when every line below is measured and met, or the limit is
written where the user sees it (app, certificate and README).

| # | Criterion | How it is measured | Now (0.13.0) |
|---|---|---|---|
| 1 | The stated uncertainty covers the reference value about 95 % of the time | `validation/manual_coverage.py` and `coverage_test.py`, on images not used to set the terms | areas: Cellpose 94 %; classic 39 % before the 7 % outline term, 95 % with it when the outline is right. Lines (with the same 7 % term): SEM 97 %, simple shapes 100 %, cells 85 %, bacteria 45 % (not met there: the edges stop inside the annotated outline; the certificate now says "soft edges" and the outer edge can be chosen for lines too). Points (simulated 1 px placement error): 95 % or more, except circles from a 45 degree arc (90 %); how far real clicks are from 1 px is not measured |
| 2 | A click on background returns nothing (under 5 %) | background clicks on annotated banks | classic: met on clean images (3 % held out, 1/72 on other sets); **not met** on grainy HRTEM (16/48 return an object, all marked to check). Cellpose 0-4/90 (AFM), 8/81 (SEM) |
| 3 | One click is right for at least 90 % of separate particles | annotated banks | Cellpose 90-100 %; classic with the outline chooser, separate particles not used to train it: SEM 68 %, cells 79 %, bacteria 93 %, nuclei 92 %, HRTEM 30-72 % (not met). Watershed candidates raise the ceiling on SEM to 96 % but cannot be picked out; no gain on independent sets (2026-12-27). The chooser learned from EMPS, BBBC038 and AFM banks, so criterion 5 needs other images; licences checked 2026-12-28 and credited in the README |
| 4 | What is often wrong says so (grains, nanorods, stars, noisy TEM) | right share of unflagged against flagged objects | Cellpose: unmarked 92-95 % right, marked 52-70 %. Classic: unmarked 85-86 %, marked 16-26 %, only half of the wrong ones are marked; no better signal found, so the certificate says so. Grains: flagged and not certified. Lines: on bacteria only 22 % are within 10 % of the annotation; they are now marked ("soft edges"), a mark that separates well on the banks (92 % against 42 % right) and weakly on independent sets (65 % against 46 %). Synthetic rods and stars: no wrong result without a mark; very noisy triangles outlined as round are now marked; noisy TEM only on synthetic images |
| 5 | Final check on images never used during development | one frozen run before 1.0 | not done; several banks were used to tune |
| 6 | Someone who has never used it gets a result without help | observed use by 3 or more people | not done, sheet ready (`particert/docs/prueba_con_usuarios.md`); notes and errors of the measuring page now in Spanish like the page (2026-12-28) |
| 7 | Nanorods and real quantum dots are tested | annotated or user images | synthetic rods and stars (width within 1 % up to noise 30; not met at noise 90; `results/shape_click.txt`), synthetic spheres, squares, triangles, hexagons, ovals and core-shell particles (`results/shape_names.txt`, 2026-12-28) and synthetic dots of 4 to 20 px (true diameter inside U in 835 of 841 from 6 px up; `results/dots_click.txt`); real images not done (CdSe needs a Dryad login) |
| 8 | Double-click apps do what the manual says on the three systems | CI smoke test that measures an image | `packaging/smoke_test.py` measures disks of known size (click, lines, threshold); passed on GitHub with the Windows, macOS and Linux executables (2026-12-25); no Cellpose inside |
| 9 | Stable certificate format and Python calls | schema versioned, changes listed | schemas for all four kinds of certificate, `docs/stability.md`, `test_stability.py` (2026-12-27); in 0.13.0 |

Order of work: 1, 2, 8, 4, 3, 7, 6, 5. Then 0.13, 0.14 ... and 1.0.

What needs the author: images of nanorods and of the usual samples with a few
reference sizes (from ImageJ or by hand), the Dryad download for CdSe, and
three people to try the app.
