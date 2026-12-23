import numpy as np
import pytest
from PIL import Image
from scipy import ndimage as ndi

from particert.cellpose_click import measure_areas_cellpose


def scene(tmp_path):
    """Two overlapping discs (radius 30), one far disc, and their true labels."""
    y, x = np.mgrid[0:240, 0:360]
    centres = ((80, 120), (122, 120), (270, 120))
    dist = np.stack([(x - cx) ** 2 + (y - cy) ** 2 for cx, cy in centres])
    lab = np.where(dist.min(axis=0) <= 900, dist.argmin(axis=0) + 1, 0)
    a = ndi.gaussian_filter(np.where(lab, 180.0, 60.0), 1) + np.random.default_rng(3).normal(0, 2, x.shape)
    path = tmp_path / "discs.png"
    Image.fromarray(np.clip(a, 0, 255).astype(np.uint8)).save(path)
    return str(path), lab


def test_one_click_takes_one_particle_of_a_cluster(tmp_path):
    path, lab = scene(tmp_path)
    cert = measure_areas_cellpose(path, [[65, 120]], 2.0, label_image=lab)
    (m,) = cert["measurements"]
    assert m["value_nm"] == pytest.approx(2 * np.sqrt((lab == 1).sum() / np.pi) * 2.0, rel=0.01)
    assert cert["segmenter"] == "cellpose"
    term = next(t for t in cert["uncertainty_budget"] if t["source"] == "segmentation")
    assert term["u_nm"] > 0.1 * cert["result"]["mean_nm"]  # the classic outline took both discs


def test_agreement_gives_a_small_uncertainty_and_empty_points_fall_back(tmp_path):
    path, lab = scene(tmp_path)
    cert = measure_areas_cellpose(path, [[270, 120], [272, 121]], 1.0, label_image=lab)
    assert cert["result"]["n"] == 1
    term = next(t for t in cert["uncertainty_budget"] if t["source"] == "segmentation")
    assert term["u_nm"] == pytest.approx(0.065 * cert["result"]["mean_nm"], rel=0.15)
    none = np.zeros_like(lab)
    assert measure_areas_cellpose(path, [[270, 120]], 1.0, label_image=none)["result"]["mean_nm"] == pytest.approx(60, rel=0.03)
