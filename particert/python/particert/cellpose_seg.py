"""Optional Cellpose segmentation for crowded and agglomerated samples.

PartiCert's own segmentation separates touching particles where a thin neck
joins them, and leaves the rest as unresolved aggregates. In densely packed
or overlapping powders (agglomerated SEM samples) most particles then stay
unmeasured, and the isolated ones that are measured need not represent the
sample. Cellpose (Stringer et al., Nat. Methods 2021; Pachitariu & Stringer,
Nat. Methods 2022; BSD-3) separates such particles far better.

Here Cellpose only decides which pixels belong to which particle. PartiCert
then traces every boundary with its own local edge criterion and builds the
whole budget, with two terms for the Cellpose segmentation:

* particle_splitting: Cellpose re-run with the diameter 20 % smaller and
  20 % larger; the spread of the three mean ECDs;
* segmentation: the scatter against expert annotation that the other terms
  do not explain, from validation (CELLPOSE_U).

The diameter Cellpose needs is taken from PartiCert's own analysis of the
same images (mean ECD of the isolated particles), so nothing has to be set
by hand. Requires ``pip install particert[cellpose]``.
"""

from __future__ import annotations

import os
import tempfile
import warnings
from pathlib import Path

import numpy as np

from ._core import collect_paths, load_image
from ._core import analyze as _analyze

#: Relative standard uncertainty of the Cellpose segmentation against expert
#: annotation, beyond the modelled terms (see validation/cellpose_validate.py).
CELLPOSE_U = 0.18
#: Below this median particle size (px) Cellpose undersized particles by
#: 12-22 % in validation, more than CELLPOSE_U covers; the certificate warns.
CELLPOSE_MIN_PX = 15.0
#: Relative change of the diameter for the particle-splitting term.
DIAMETER_SPREAD = 0.2
MODEL = "cyto3"

# Options that change how the images are read or which particles are kept;
# they are passed to the first (diameter) analysis too.
_READ_OPTIONS = ("pixel_size_nm", "polarity", "sigma", "min_area_px", "crop_bottom", "regions_file", "afm", "support")


def _model(model_type: str):
    try:
        with warnings.catch_warnings():  # torch/cellpose deprecation noise
            warnings.simplefilter("ignore", FutureWarning)
            from cellpose import models
    except ImportError as e:  # pragma: no cover - depends on the extra
        raise ImportError("segmenter='cellpose' needs Cellpose: pip install particert[cellpose]") from e
    threads = os.environ.get("PARTICERT_THREADS")
    if threads:
        import torch

        torch.set_num_threads(int(threads))
    return models.Cellpose(model_type=model_type, gpu=False)


def isolated_diameter_px(paths, **kwargs) -> float | None:
    """Mean ECD (px) of the particles PartiCert's own segmentation measures."""
    opts = {k: v for k, v in kwargs.items() if k in _READ_OPTIONS}
    try:
        cert, csv, _ = _analyze(list(paths), None, selection_test=False, bootstrap=200, **opts)
    except ValueError:
        return None
    import csv as _csv
    import io
    import json

    px = {Path(i["file"]).name: i["pixel_size_nm"] for i in json.loads(cert)["inputs"]}
    d = [float(r["ecd_nm"]) / px[Path(r["image"]).name]
         for r in _csv.DictReader(io.StringIO(csv)) if r["included"] == "true" and Path(r["image"]).name in px]
    return float(np.mean(d)) if len(d) >= 5 else None


def segment(paths, out_dir: str | os.PathLike, diameter_px: float | None = None, model_type: str = MODEL,
            spread: float = DIAMETER_SPREAD, crop_bottom: int = 0, progress=None,
            regions_file: str | os.PathLike | None = None) -> tuple[list[str], float | None]:
    """Cellpose label images for every image of ``paths`` at the diameter and
    at diameter x (1 -/+ spread). Writes <out_dir>/{nominal,smaller,larger}/
    <stem>_labels.tif; returns the three folders and the diameter used.
    With an analysis region ("crop" in ``regions_file``) only that region is
    segmented; the label image keeps the size of the whole image."""
    import json

    import tifffile

    regions = {}
    if regions_file:
        with open(regions_file, encoding="utf-8") as fh:
            regions = json.load(fh)

    files = collect_paths([os.fspath(p) for p in paths])
    model = _model(model_type)
    out = Path(out_dir)
    dirs = [out / "nominal", out / "smaller", out / "larger"]
    for d in dirs:
        d.mkdir(parents=True, exist_ok=True)
    diams = [diameter_px] if diameter_px is None else [diameter_px, diameter_px * (1 - spread), diameter_px * (1 + spread)]
    for i, f in enumerate(files):
        w, h, raw, *_ = load_image(f, crop_bottom)
        img = np.frombuffer(raw, dtype="<f4").reshape(h, w)
        crop = (regions.get(Path(f).name) or {}).get("crop")
        x0, y0, x1, y1 = (0, 0, w, h) if not crop else (crop[0], crop[1], min(crop[2], w), min(crop[3], h))
        for d, dn in zip(dirs, diams):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                warnings.simplefilter("ignore", FutureWarning)
                part = model.eval(img[y0:y1, x0:x1], diameter=dn, channels=[0, 0])[0]
            lab = np.zeros((h, w), np.uint32)
            lab[y0:y1, x0:x1] = part
            tifffile.imwrite(d / f"{Path(f).stem}_labels.tif", lab)
        if progress:
            progress(i + 1, len(files))
    return [str(d) for d in dirs[: len(diams)]], diameter_px


def analyze_cellpose(paths, out_dir=None, diameter_px: float | None = None, model_type: str = MODEL,
                     masks_out: str | os.PathLike | None = None, progress=None, masks_u: float = CELLPOSE_U,
                     **kwargs):
    """Cellpose segmentation + PartiCert measurement and budget.

    Returns the (certificate JSON, particles CSV, summary) triple of the core
    analysis. ``masks_out`` keeps the Cellpose label images; ``masks_u``
    overrides the validated segmentation uncertainty (for validation).
    """
    for k in ("masks_dir", "masks_alt", "masks_source", "masks_min_px"):
        if k in kwargs:
            raise ValueError(f"{k} cannot be combined with segmenter='cellpose'")
    paths = [os.fspath(p) for p in paths]
    auto = diameter_px is None
    if auto:
        diameter_px = isolated_diameter_px(paths, **kwargs)
    tmp = None
    if masks_out is None:
        tmp = tempfile.TemporaryDirectory(prefix="particert_cellpose_")
        masks_out = tmp.name
    try:
        dirs, d = segment(paths, masks_out, diameter_px, model_type, crop_bottom=kwargs.get("crop_bottom", 0),
                          progress=progress, regions_file=kwargs.get("regions_file"))
        if d is None:
            src = f"Cellpose {model_type} at the diameter Cellpose estimated, as PartiCert found too few isolated particles"
        else:
            how = "from PartiCert's isolated particles" if auto else "given by the user"
            src = (f"Cellpose {model_type} at diameter {d:.1f} px {how}, alternatives x{1 - DIAMETER_SPREAD:.1f} "
                   f"and x{1 + DIAMETER_SPREAD:.1f}")
        return _analyze(paths, None if out_dir is None else os.fspath(out_dir), masks_dir=dirs[0],
                        masks_alt=dirs[1:], masks_u=masks_u, masks_source=src,
                        masks_min_px=CELLPOSE_MIN_PX, **kwargs)
    finally:
        if tmp is not None:
            tmp.cleanup()
