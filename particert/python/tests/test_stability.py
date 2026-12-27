"""The Python calls and certificate formats of docs/stability.md.

A failure here means a change that users' scripts would notice: if it is
intended, change the version, the schema, docs/stability.md and CHANGELOG.md
together with this file."""

import importlib
import inspect
import json
from pathlib import Path

import numpy as np
import pytest
from scipy import ndimage

from particert._core import analyze as core_analyze
from particert.manual import measure_areas, measure_lines, write
from particert.points import measure_points
from particert.threshold import measure_threshold

SCHEMAS = Path(__file__).resolve().parents[2] / "schema"
M = "particert.manual"
CALLS = {
    ("particert", "analyze"): "(paths, out_dir=None, segmenter='particert', **kwargs)",
    ("particert", "report"): "(out_dir, images, html_path=None, title=None)",
    ("particert", "certificate_pdf"): "(out_dir, pdf_path=None, title=None)",
    (M, "measure_lines"): "(image, lines, pixel_size_nm=None, *, across=True, snap=True, edge_level=0.5, "
                          "pixel_size_u=0.02, what='width')",
    (M, "measure_areas"): "(image, points, pixel_size_nm=None, *, shape='auto', edge_level=0.5, pixel_size_u=0.02)",
    (M, "scale_bar"): "(image, x0, y0, x1, y1)",
    (M, "write"): "(cert, out_dir)",
    (M, "report_html"): "(cert, image_path)",
    ("particert.points", "measure_points"): "(kind, points, pixel_size_nm, *, point_u_px=1.0, pixel_size_u=0.02)",
    ("particert.threshold", "measure_threshold"): "(image, pixel_size_nm=None, *, level=None, bright=None, "
        "min_area_px=20, max_area_px=0, min_circularity=0.0, exclude_edges=True, fill_holes=True, watershed=False, "
        "pixel_size_u=0.02)",
    ("particert.grains", "measure_grains"): "(image, points, pixel_size_nm=None, *, pixel_size_u=0.02)",
    ("particert.cellpose_click", "measure_areas_cellpose"): "(image, points, pixel_size_nm=None, *, shape='auto', "
        "pixel_size_u=0.02, edge_level=0.5)",
}
# Parameters that exist for the studies and tests, with no promise.
INTERNAL = {"choose", "label_image", "second", "_"}


def _plain(function):
    s = inspect.signature(function)
    keep = [p.replace(annotation=p.empty) for p in s.parameters.values() if p.name not in INTERNAL]
    return str(s.replace(parameters=keep, return_annotation=s.empty))


@pytest.mark.parametrize("module,name", CALLS)
def test_call_is_unchanged(module, name):
    assert _plain(getattr(importlib.import_module(module), name)) == CALLS[module, name]


def test_analyze_options_are_still_accepted():
    have = set(inspect.signature(core_analyze).parameters)
    promised = {"pixel_size_nm", "polarity", "sigma", "min_area_px", "cal_rel_u", "segmentation_u", "edge_level",
                "edge_range", "edge_level_u", "crop_bottom", "bootstrap", "seed", "target_rel", "split_touching",
                "save_masks", "masks_dir", "regions_file", "afm", "support", "auto_support", "fibres"}
    assert promised <= have, promised - have


def _image():
    img = np.full((240, 320), 60.0)
    yy, xx = np.mgrid[:240, :320]
    for x, y in ((60, 60), (160, 60), (260, 60), (60, 170), (160, 170)):
        img[(xx - x) ** 2 + (yy - y) ** 2 <= 30**2] = 190.0
    return ndimage.gaussian_filter(img, 1.0) + np.random.default_rng(6).normal(0, 2, img.shape)


def _check(value, schema):
    jsonschema = pytest.importorskip("jsonschema")
    jsonschema.validate(json.loads(json.dumps(value)), json.loads((SCHEMAS / schema).read_text(encoding="utf-8")))


def test_manual_certificates_and_tables(tmp_path):
    img = _image()
    certs = {"lines": measure_lines(img, [(60, 30, 60, 90), (160, 30, 160, 90)], 1.0),
             "areas": measure_areas(img, [(60, 60), (160, 60)], 1.0),
             "threshold": measure_threshold(img, 1.0)}
    headers = {"lines": "number,x0_px,y0_px,x1_px,y1_px,value_nm,expanded_uncertainty_nm,edges_found,in_mean",
               "areas": "number,x_px,y_px,equivalent_diameter_nm,expanded_uncertainty_nm,area_nm2,feret_max_nm,"
                        "feret_min_nm,shape,length_nm,width_nm,inner_diameter_nm,wall_nm"}
    headers["threshold"] = headers["areas"]
    for name, cert in certs.items():
        assert cert["schema_version"] == "1.0"
        _check(cert, "manual_certificate.schema.json")
        write(cert, str(tmp_path / name))
        assert (tmp_path / name / "measurements.csv").read_text(encoding="utf-8").splitlines()[0] == headers[name]


def test_points_result():
    for kind, points in (("circle", [(0, 10), (10, 0), (20, 10)]), ("angle", [(10, 0), (0, 0), (0, 10)])):
        _check(measure_points(kind, points, 2.0), "points.schema.json")
