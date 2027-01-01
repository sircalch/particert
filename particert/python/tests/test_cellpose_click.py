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


def test_a_gap_between_particles_is_marked():
    yy, xx = np.mgrid[:300, :300]
    img, lab = np.full((300, 300), 40.0), np.zeros((300, 300), dtype=np.int32)
    for k in range(6):  # a ring of six touching spheres
        t = np.pi / 3 * k
        disk = np.hypot(xx - 150 - 60 * np.cos(t), yy - 150 - 60 * np.sin(t)) <= 30
        img[disk], lab[disk] = 180.0, k + 1
    img = ndi.gaussian_filter(img, 1.0) + np.random.default_rng(1).normal(0, 2, img.shape)
    middle = (np.hypot(xx - 150, yy - 150) <= 34) & (lab == 0)
    lab[middle] = 7  # Cellpose sometimes labels the gap
    c = measure_areas_cellpose(img, [[150, 150], [210, 150]], 1.0, label_image=lab)
    assert [m["check"] for m in c["measurements"]] == [True, False]
    assert any("object 1: it may be the gap" in w for w in c["warnings"])
    img[middle] += 90  # a real particle there, darker than its neighbours
    c = measure_areas_cellpose(img, [[150, 150]], 1.0, label_image=lab)
    assert not c["measurements"][0]["check"]


def test_a_click_at_the_edge_of_the_outline_is_marked():
    yy, xx = np.mgrid[:200, :200]
    big, behind = np.hypot(xx - 90, yy - 100) <= 40, np.hypot(xx - 118, yy - 100) <= 25
    img = np.full((200, 200), 40.0)
    img[behind], img[big] = 150.0, 180.0
    img = ndi.gaussian_filter(img, 1.0) + np.random.default_rng(1).normal(0, 2, img.shape)
    lab = (big | behind).astype(np.int32)  # Cellpose joined the half hidden one
    for point, marked in (([137, 100], True), ([92, 100], False)):
        c = measure_areas_cellpose(img, [point], 1.0, label_image=lab)
        assert c["measurements"][0]["check"] is marked
        assert any("the click is at the edge" in w for w in c["warnings"]) is marked


def test_two_clicks_divide_particles_that_cellpose_joined():
    yy, xx = np.mgrid[:200, :200]
    big, behind = np.hypot(xx - 80, yy - 100) <= 40, np.hypot(xx - 125, yy - 100) <= 25
    img = np.full((200, 200), 40.0)
    img[behind], img[big] = 130.0, 180.0
    img = ndi.gaussian_filter(img, 1.0) + np.random.default_rng(1).normal(0, 2, img.shape)
    lab = (big | behind).astype(np.int32)
    c = measure_areas_cellpose(img, [[75, 100], [135, 100]], 1.0, label_image=lab)
    first, second = c["measurements"]
    assert abs(first["value_nm"] / 80 - 1) < 0.05 and first["check"] and second["check"]
    assert abs(second["value_nm"] / (2 * np.sqrt((behind & ~big).sum() / np.pi)) - 1) < 0.08
    assert sum("divided between the clicks" in w for w in c["warnings"]) == 2
    c = measure_areas_cellpose(img, [[75, 100], [80, 104]], 1.0, label_image=lab)  # a double click
    assert len(c["measurements"]) == 1 and any("counted once" in w for w in c["warnings"])


def test_an_outline_of_one_pixel_is_drawn():
    from particert.cellpose_click import _raster

    assert np.argwhere(_raster([[3, 2]], (6, 6))).tolist() == [[2, 3]]
