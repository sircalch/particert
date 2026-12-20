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


def _disks_with_labels(img_dir, lab_dirs, n=35, r=10.0, size=320):
    """One image of n blurred disks and, per (folder, radius) in lab_dirs, a
    label image of the same disks drawn with that radius."""
    rng = np.random.default_rng(7)
    yy, xx = np.mgrid[0:size, 0:size] + 0.5
    centres = []
    while len(centres) < n:
        c = rng.uniform(r + 6, size - r - 6, 2)
        if all(np.hypot(*(c - d)) > 2 * r + 8 for d in centres):
            centres.append(c)
    img = np.zeros((size, size))
    for cy, cx in centres:
        img = np.maximum(img, np.clip(r + 0.5 - np.hypot(yy - cy, xx - cx), 0, 1))
    tifffile.imwrite(img_dir / "ext.tif", (40 + 150 * img + rng.uniform(-3, 3, img.shape)).astype(np.uint8))
    for d, rl in lab_dirs:
        d.mkdir(parents=True, exist_ok=True)
        lab = np.zeros((size, size), np.uint32)
        for i, (cy, cx) in enumerate(centres, 1):
            lab[np.hypot(yy - cy, xx - cx) <= rl] = i
        tifffile.imwrite(d / "ext_labels.tif", lab)


def test_external_masks_budget_terms_and_small_particle_warning(tmp_path):
    imgs = tmp_path / "imgs"
    imgs.mkdir()
    nom, small, large = tmp_path / "nom", tmp_path / "small", tmp_path / "large"
    _disks_with_labels(imgs, [(nom, 10), (small, 8), (large, 12)])
    base = dict(pixel_size_nm=2.0, bootstrap=200, masks_dir=str(nom), masks_source="test tool")

    bare = particert.analyze(imgs, **base).certificate
    sources = {t["source"] for t in bare["uncertainty_budget"]}
    assert "particle_splitting" not in sources and "segmentation" not in sources
    assert any("not in the budget" in w for w in bare["warnings"])

    full = particert.analyze(imgs, masks_alt=[str(small), str(large)], masks_u=0.1, masks_min_px=50.0,
                             **base).certificate
    terms = {t["source"]: t for t in full["uncertainty_budget"]}
    assert terms["particle_splitting"]["u_nm"] > 0
    m = full["result"]["mean_ecd_nm"]
    assert terms["segmentation"]["u_nm"] == pytest.approx(0.1 * m, rel=1e-9)
    assert "test tool" in terms["segmentation"]["basis"]
    assert not any("not in the budget" in w for w in full["warnings"])
    assert any("below the 50 px" in w for w in full["warnings"])
    assert full["parameters"]["external_masks_min_px"] == 50.0

    ok = particert.analyze(imgs, masks_alt=[str(small)], masks_u=0.1, masks_min_px=5.0, **base).certificate
    assert not any("px down to which" in w for w in ok["warnings"])


def test_masks_alt_needs_masks_dir(tmp_path):
    imgs = tmp_path / "imgs"
    imgs.mkdir()
    _disks_with_labels(imgs, [(tmp_path / "alt", 10)])
    with pytest.raises(ValueError, match="masks_alt needs masks_dir"):
        particert.analyze(imgs, pixel_size_nm=2.0, masks_alt=[str(tmp_path / "alt")])


def test_unknown_segmenter_is_rejected(tmp_path):
    with pytest.raises(ValueError):
        particert.analyze(tmp_path, segmenter="nope")


def test_external_masks_of_the_whole_image_with_an_analysis_region(tmp_path):
    imgs = tmp_path / "imgs"
    imgs.mkdir()
    nom = tmp_path / "nom"
    _disks_with_labels(imgs, [(nom, 10)])
    whole = particert.analyze(imgs, pixel_size_nm=2.0, bootstrap=200, masks_dir=str(nom)).certificate
    reg = tmp_path / "regions.json"
    reg.write_text(json.dumps({"ext.tif": {"crop": [0, 0, 320, 200], "exclude": []}}))
    part = particert.analyze(imgs, pixel_size_nm=2.0, bootstrap=200, masks_dir=str(nom),
                             regions_file=str(reg)).certificate
    assert 0 < part["result"]["n_particles"] < whole["result"]["n_particles"]
    assert part["result"]["mean_ecd_nm"] == pytest.approx(whole["result"]["mean_ecd_nm"], rel=0.03)
