"""PartiCert: particle size from SEM/TEM images with a full uncertainty budget.

Example
-------
>>> import particert
>>> res = particert.analyze("my_sem_images/", out_dir="results")
>>> print(res.summary)
>>> res.certificate["result"]["statement"]
>>> df = res.particles()          # pandas DataFrame (if pandas is installed)
>>> particert.analyze("my_sem_images/", out_dir="results", save_masks=True)
>>> particert.report("results", "my_sem_images/")   # interactive results/report.html
>>> particert.certificate_pdf("results")             # printable results/certificate.pdf
"""

from __future__ import annotations

import io
import json
import os
from dataclasses import dataclass
from typing import Iterable, Union

from ._core import __version__
from ._core import analyze as _analyze
from .pdf import certificate_pdf
from .report import report

PathLike = Union[str, os.PathLike]

__all__ = ["analyze", "report", "certificate_pdf", "Result", "__version__"]


@dataclass
class Result:
    certificate: dict
    particles_csv: str
    summary: str

    @property
    def mean_nm(self) -> float:
        r = self.certificate["result"]
        return r["mean_diameter_nm"] if self.certificate.get("mode") == "fibres" else r["mean_ecd_nm"]

    @property
    def expanded_uncertainty_nm(self) -> float:
        return self.certificate["result"]["expanded_uncertainty_nm"]

    def particles(self):
        """Per-particle table as a pandas DataFrame."""
        import pandas as pd

        return pd.read_csv(io.StringIO(self.particles_csv))

    def __repr__(self) -> str:
        return f"<particert.Result {self.certificate['result']['statement']}>"


def analyze(paths: Union[PathLike, Iterable[PathLike]], out_dir: PathLike | None = None,
            segmenter: str = "particert", **kwargs) -> Result:
    """Analyse images (TIFF, Gatan .dm3/.dm4, PNG, JPEG, BMP, GIF, WebP; files or folders) of one sample.

    Keyword arguments mirror the command-line options: pixel_size_nm,
    polarity ("auto" | "bright" | "dark"), sigma, min_area_px, cal_rel_u, segmentation_u,
    edge_level, edge_range, edge_level_u, texture_filter, small_object_check, crop_bottom, bootstrap, seed, target_rel,
    aggregate_solidity, include_definitional, blur_correction, border_correction, split_touching,
    fragment_ratio, neck_ratio, neck_range, save_masks (needed for report()),
    afm (images are AFM height maps saved as pictures: level them, particles
    high; native .gwy/.ibw/Nanoscope files need no flag), support (small
    particles on a grainy support film: flatten the background and detect
    beyond the support's noise), auto_support (default True: use the
    support-film analysis by itself on noisy images left mostly in
    unresolved aggregates), masks_dir,
    regions_file (JSON with per-image analysis region and ignored
    zones), selection_test, spike_rounds, spikes_per_image,
    fibres (fibre mode: mean diameter of fibre pieces between crossings,
    for electrospun mats, nanowires and filaments; the table is then one
    row per fibre piece and is written as fibres.csv).

    segmenter="cellpose" (needs ``pip install particert[cellpose]``) lets
    Cellpose separate the particles of crowded or agglomerated samples;
    PartiCert still traces the edges and builds the budget, adding the
    Cellpose splitting and segmentation terms. Extra keywords:
    diameter_px (default: from PartiCert's isolated particles), masks_out
    (folder to keep the Cellpose label images), progress (callback(i, n)).
    """
    if isinstance(paths, (str, os.PathLike)):
        paths = [paths]
    if segmenter == "cellpose":
        from .cellpose_seg import analyze_cellpose

        cert, csv, summary = analyze_cellpose(paths, out_dir, **kwargs)
    elif segmenter == "particert":
        cert, csv, summary = _analyze([os.fspath(p) for p in paths],
                                      None if out_dir is None else os.fspath(out_dir), **kwargs)
    else:
        raise ValueError(f"segmenter must be 'particert' or 'cellpose' (got {segmenter!r})")
    return Result(json.loads(cert), csv, summary)
