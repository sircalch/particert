"""Tests of the Python API, the report and the certificate schema."""

import json
import re
from pathlib import Path

import numpy as np
import pytest
import tifffile

import particert

SCHEMA = Path(__file__).resolve().parents[2] / "schema" / "certificate.schema.json"


def disks(path, n=20, r=10.0, seed=0, size=256, bright=True):
    """Blurred disks on a noisy background; returns the true mean diameter (px)."""
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[0:size, 0:size] + 0.5
    img = np.zeros((size, size))
    centres = []
    while len(centres) < n:
        c = rng.uniform(r + 4, size - r - 4, 2)
        if all(np.hypot(*(c - d)) > 2 * r + 6 for d in centres):
            centres.append(c)
    for cy, cx in centres:
        img = np.maximum(img, np.clip(r + 0.5 - np.hypot(yy - cy, xx - cx), 0, 1))
    k = np.ones((3, 3)) / 9
    pad = np.pad(img, 1, mode="edge")
    img = sum(pad[i:i + size, j:j + size] * k[i, j] for i in range(3) for j in range(3))
    level = 40 + 150 * img if bright else 200 - 150 * img
    tifffile.imwrite(path, np.clip(level + rng.uniform(-3, 3, img.shape), 0, 255).astype(np.uint8))
    return 2 * r


@pytest.fixture(scope="module")
def sample(tmp_path_factory):
    d = tmp_path_factory.mktemp("imgs")
    truth = [disks(d / f"img{i}.tif", seed=i) for i in range(3)]
    return d, float(np.mean(truth))


def test_version_matches_core():
    assert re.fullmatch(r"\d+\.\d+\.\d+", particert.__version__)


def test_analyze_covers_truth(sample, tmp_path):
    d, truth_px = sample
    res = particert.analyze(d, out_dir=tmp_path, pixel_size_nm=2.0, bootstrap=300)
    r = res.certificate["result"]
    assert r["certified"] and r["budget_complete"]
    assert abs(res.mean_nm - 2.0 * truth_px) <= res.expanded_uncertainty_nm
    assert r["coverage_factor"] >= 2.0
    for f in ("certificate.json", "particles.csv", "summary.txt"):
        assert (tmp_path / f).is_file()
    df = res.particles()
    assert df["included"].sum() == r["n_particles"]


def test_dark_polarity(tmp_path):
    for i in range(3):
        disks(tmp_path / f"t{i}.tif", seed=10 + i, bright=False)
    res = particert.analyze(tmp_path, pixel_size_nm=1.0, polarity="dark", bootstrap=200)
    assert abs(res.mean_nm - 20.0) <= res.expanded_uncertainty_nm


@pytest.mark.parametrize("kw", [dict(edge_range=0.0), dict(edge_range=0.7), dict(target_rel=0.0),
                                dict(neck_ratio=2.0), dict(polarity="sideways"), dict(spikes_per_image=10**6)])
def test_invalid_parameters_raise(sample, kw):
    d, _ = sample
    with pytest.raises(ValueError):
        particert.analyze(d, pixel_size_nm=2.0, **kw)


def test_missing_pixel_size_raises(sample):
    d, _ = sample
    with pytest.raises(ValueError, match="pixel size"):
        particert.analyze(d)


def test_deterministic_hash(sample):
    d, _ = sample
    a = particert.analyze(d, pixel_size_nm=2.0, bootstrap=200)
    b = particert.analyze(d, pixel_size_nm=2.0, bootstrap=200)
    assert a.certificate["result_hash"] == b.certificate["result_hash"]


def test_certificate_matches_schema(sample):
    jsonschema = pytest.importorskip("jsonschema")
    d, _ = sample
    cert = particert.analyze(d, pixel_size_nm=2.0, bootstrap=200).certificate
    jsonschema.validate(cert, json.loads(SCHEMA.read_text(encoding="utf-8")))


def test_report_html(sample, tmp_path):
    d, _ = sample
    particert.analyze(d, out_dir=tmp_path, pixel_size_nm=2.0, bootstrap=200, save_masks=True)
    html = Path(particert.report(tmp_path, d)).read_text(encoding="utf-8")
    assert "<html" in html.lower() and "Uncertainty budget" in html


def _pdf_text(path):
    pypdf = pytest.importorskip("pypdf")
    reader = pypdf.PdfReader(str(path), strict=True)
    return "\n".join(p.extract_text() for p in reader.pages)


def test_certificate_pdf(sample, tmp_path):
    d, _ = sample
    res = particert.analyze(d, out_dir=tmp_path, pixel_size_nm=2.0, bootstrap=200)
    pdf = Path(particert.certificate_pdf(tmp_path, title="Test sample"))
    raw = pdf.read_bytes()
    assert raw.startswith(b"%PDF-1.4") and raw.rstrip().endswith(b"%%EOF")
    text = _pdf_text(pdf)
    flat = " ".join(text.split())
    assert "Certified: an uncertainty statement is issued." in flat and "Not certified" not in flat
    assert "Test sample" in flat and f"{res.mean_nm:.2f}" in flat
    assert res.certificate["result_hash"] in text.replace("\n", "")
    for img in res.certificate["inputs"]:
        assert img["sha256"] in text.replace("\n", "").replace(" ", "")


def test_not_certified_outputs_state_the_reason(tmp_path):
    # Ten particles: below the 30-particle minimum, so no certificate.
    d = tmp_path / "imgs"
    d.mkdir()
    disks(d / "few.tif", n=10, seed=3)
    out = tmp_path / "out"
    res = particert.analyze(d, out_dir=out, pixel_size_nm=2.0, bootstrap=200, save_masks=True)
    assert res.certificate["result"]["certified"] is False
    text = _pdf_text(particert.certificate_pdf(out))
    flat = " ".join(text.split())
    assert "Not certified (too few particles): no uncertainty statement is issued." in flat
    assert "fewer than 30 particles were measured" in flat and "not a result for the sample" in flat
    html = Path(particert.report(out, d)).read_text(encoding="utf-8")
    assert "too few particles" in html
