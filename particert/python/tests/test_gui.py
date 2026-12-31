"""Tests of the browser app's server (particert.gui): upload, preview,
measurement, downloads and the access checks."""

import json
from pathlib import Path
import threading
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer

import numpy as np
import pytest
import tifffile

from particert import gui

from test_particert import disks


@pytest.fixture()
def app(tmp_path):
    a = gui.App(str(tmp_path / "root"))
    a.server = ThreadingHTTPServer(("127.0.0.1", 0), gui._handler(a))
    th = threading.Thread(target=a.server.serve_forever, daemon=True)
    th.start()
    a.base = f"http://127.0.0.1:{a.server.server_address[1]}"
    yield a
    a.server.shutdown()
    a.server.server_close()


def call(app, path, body=None, data=None, token=True, method=None, host=None):
    headers = {}
    if token:
        headers["X-PartiCert-Token"] = app.token
    if host:
        headers["Host"] = host
    if body is not None:
        data = json.dumps(body).encode()
        headers["Content-Type"] = "application/json"
    req = urllib.request.Request(app.base + path, data=data, headers=headers, method=method)
    try:
        with urllib.request.urlopen(req) as r:
            return r.status, r.read(), r.headers
    except urllib.error.HTTPError as e:
        return e.code, e.read(), e.headers


def upload(app, path):
    code, body, _ = call(app, f"/api/upload?name={path.name}", data=path.read_bytes())
    assert code == 200, body
    return json.loads(body)


def test_page_needs_token(app):
    assert call(app, "/", token=False)[0] == 403
    code, body, _ = call(app, f"/?t={app.token}", token=False)
    assert code == 200 and b"PartiCert" in body and app.token.encode() in body


def test_foreign_host_and_missing_token_are_refused(app):
    assert call(app, "/api/files", host="evil.example:80")[0] == 403
    assert call(app, "/api/run", body={}, token=False)[0] == 403


def test_upload_preview_measure_download(app, tmp_path):
    files = []
    for i in range(3):
        p = tmp_path / f"img{i}.tif"
        disks(p, seed=i)
        files.append(upload(app, p))
    assert [f["w"] for f in files] == [256] * 3 and files[0]["px"] is None
    assert files[0]["thumb"]
    code, body, _ = call(app, "/api/files")
    assert code == 200 and len(json.loads(body)) == 3
    ids = [f["id"] for f in files]
    params = {"pixel_size_nm": 2.0, "bootstrap": 300, "unknown_option": 5}

    code, body, _ = call(app, "/api/run", body={"ids": ids, "params": params, "preview": True})
    pv = json.loads(body)
    assert code == 200, pv
    assert pv["n"] >= 15 and pv["w"] == 256 and pv["img"] and pv["lab"]
    assert any(p["s"] == "included" for p in pv["parts"].values())

    code, body, _ = call(app, "/api/run", body={"ids": ids, "params": params, "title": "test sample"})
    res = json.loads(body)
    assert code == 200, res
    assert res["certified"] and abs(res["mean"] - 40.0) <= res["U"] and res["k"] >= 2
    for name, kind in [("certificate.pdf", b"%PDF"), ("report.html", b"<!DOCTYPE html>"),
                       ("particles.csv", b"image,"), ("certificate.json", b"{"), ("results.zip", b"PK")]:
        code, body, _ = call(app, f"/run/{res['run']}/{name}?t={app.token}", token=False)
        assert code == 200 and body.startswith(kind), name
    assert call(app, f"/run/{res['run']}/certificate.pdf?t=wrong", token=False)[0] == 403
    assert call(app, f"/run/{res['run']}/../secret?t={app.token}", token=False)[0] == 404

    assert call(app, "/api/remove", body={"id": ids[0]})[0] == 200
    assert len(json.loads(call(app, "/api/files")[1])) == 2


def test_bad_inputs_give_clear_errors(app, tmp_path):
    p = tmp_path / "notes.txt"
    p.write_text("hello")
    code, body, _ = call(app, "/api/upload?name=notes.txt", data=p.read_bytes())
    assert code == 400 and b"TIFF" in body
    q = tmp_path / "broken.tif"
    q.write_bytes(b"II*\x00garbage")
    code, body, _ = call(app, "/api/upload?name=broken.tif", data=q.read_bytes())
    assert code == 400
    flat = tmp_path / "flat.tif"
    tifffile.imwrite(flat, np.full((64, 64), 100, np.uint8))
    f = upload(app, flat)
    assert call(app, "/api/upload?name=flat.tif", data=flat.read_bytes())[0] == 400  # duplicate name
    code, body, _ = call(app, "/api/run", body={"ids": [f["id"]], "params": {"pixel_size_nm": 1}, "preview": True})
    assert code == 400 and b"measurable particles" in body
    code, body, _ = call(app, "/api/run", body={"ids": [f["id"]], "params": {"polarity": "sideways"}})
    assert code == 400 and b"polarity" in body
    code, body, _ = call(app, "/api/run", body={"ids": [], "params": {}})
    assert code == 400 and b"no images" in body


def test_a_large_rejected_upload_gets_its_reason(app):
    # Answered before the file was read, the connection was cut on Windows.
    for _ in range(3):
        code, body, _h = call(app, "/api/upload?name=notes.txt", data=bytes(20_000_000))
        assert code == 400 and b"TIFF" in body


def test_upload_name_is_sanitised(app, tmp_path):
    p = tmp_path / "a.tif"
    disks(p, seed=1)
    code, body, _ = call(app, "/api/upload?name=..%2F..%2Fevil.tif", data=p.read_bytes())
    assert code == 200
    info = json.loads(body)
    assert info["name"] == "evil.tif"
    stored = app.files[info["id"]]["path"]
    assert stored.startswith(app.root)


def test_report_reads_dm_like_analysis(tmp_path):
    # load_gray is what the report and the app use to show an image: it
    # must return the analysed area (data bar and bottom crop removed).
    from particert.report import load_gray

    p = tmp_path / "x.tif"
    disks(p, seed=3)
    a, px = load_gray(p, crop_bottom=6)
    assert a.shape == (250, 256) and px is None and a.dtype == np.float32


def test_png_and_jpeg_are_read_and_measured_like_tiff(app, tmp_path):
    from PIL import Image

    from particert.report import load_gray

    tif = tmp_path / "a.tif"
    disks(tif, seed=3)
    a = np.asarray(Image.open(tif))
    png, jpg = tmp_path / "a.png", tmp_path / "a.jpg"
    Image.fromarray(a).save(png)
    Image.fromarray(a).convert("RGB").save(jpg, quality=95)
    assert np.array_equal(load_gray(png)[0], load_gray(tif)[0])
    g_jpg = load_gray(jpg)[0]  # grey saved as RGB: read as one channel
    assert g_jpg.shape == a.shape and np.abs(g_jpg - a).mean() < 3

    means = {}
    for p in (tif, png, jpg):
        f = upload(app, p)
        code, body, _ = call(app, "/api/run", body={"ids": [f["id"]], "params": {"pixel_size_nm": 2.0}, "preview": True})
        assert code == 200, body
        means[p.suffix] = json.loads(body)["mean"]
    assert means[".png"] == means[".tif"]
    assert abs(means[".jpg"] - means[".tif"]) < 0.03 * means[".tif"]


def test_scale_bar_image_and_ping(app, tmp_path):
    p = tmp_path / "bar.tif"
    disks(p, seed=4)
    f = upload(app, p)
    code, body, _ = call(app, f"/api/image?id={f['id']}")
    j = json.loads(body)
    assert code == 200 and (j["w"], j["h"]) == (f["w"], f["h"]) and j["png"]
    assert call(app, "/api/image?id=nope")[0] == 400
    assert call(app, "/api/ping", body={})[0] == 200
    code, body, _ = call(app, "/api/upload?name=notes.txt", data=b"hello")
    assert code == 400 and b"not an image" in body


def test_regions_and_panels(tmp_path):
    """Zones crop/ignore; a composite figure splits into panels, each with its own scale."""
    import numpy as np
    from PIL import Image

    from particert import analyze
    from particert.panels import find_panels

    rng = np.random.default_rng(3)
    tile = rng.normal(60, 8, (200, 220)).clip(0, 255).astype(np.uint8)  # micrographs are noisy
    yy, xx = np.mgrid[:200, :220]
    for _ in range(25):
        cy, cx = rng.integers(15, 185), rng.integers(15, 205)
        tile[(yy - cy) ** 2 + (xx - cx) ** 2 < 36] = 200
    fig = np.zeros((420, 470), np.uint8)
    fig[5:205, 5:225] = tile
    fig[215:415, 240:460] = tile
    assert find_panels(fig) == [[5, 5, 225, 205], [240, 215, 460, 415]]
    assert find_panels(tile) == [[0, 0, 220, 200]]
    p = tmp_path / "fig.png"
    Image.fromarray(fig).save(p)
    reg = tmp_path / "reg.json"
    reg.write_text('{"fig.png": {"crop": [5, 5, 225, 205], "exclude": [[150, 150, 225, 205]], "pixel_size_nm": 3}}')
    c = analyze(p, regions_file=str(reg), selection_test=False, bootstrap=50).certificate
    inp = c["inputs"][0]
    assert (inp["width_px"], inp["height_px_analyzed"], inp["pixel_size_nm"]) == (220, 200, 3.0)
    assert "regions file" in inp["scale_source"]
    assert "touching_ignored_zones" in c["excluded"]


def test_shape_classes():
    import math

    from particert.shape import classify

    s = 50.0
    ecd = lambda a: 2 * math.sqrt(a / math.pi)  # noqa: E731
    assert classify(ecd(s * s), s * math.sqrt(2), s) == ("square", classify(ecd(s * s), s * math.sqrt(2), s)[1])
    assert abs(classify(ecd(s * s), s * math.sqrt(2), s)[1] - s) < 1e-9
    k, e = classify(ecd(math.sqrt(3) / 4 * s * s), s, s * math.sqrt(3) / 2)
    assert k == "triangle" and abs(e - s) < 1e-9
    assert classify(40, 40, 40)[0] == "round"
    assert classify(30, 100, 20)[0] == "rod"


def _rod_rows(n, length, width, seed=0):
    import math
    import random

    rnd = random.Random(seed)
    rows = []
    for _ in range(n):
        ln, wd = length * rnd.uniform(0.9, 1.1), width * rnd.uniform(0.9, 1.1)
        area = wd * ln - (1 - math.pi / 4) * wd * wd
        ecd = 2 * math.sqrt(area / math.pi)
        rows.append({"ecd_nm": ecd, "feret_max_nm": ln, "feret_min_nm": wd + 0.5, "aspect_ratio": ln / (wd + 0.5)})
    return rows


def _cert(m_ecd=30.0):
    return {"result": {"mean_ecd_nm": m_ecd}, "parameters": {"calibration_relative_u": 0.02},
            "inputs": [{"pixel_size_nm": 1.0}],
            "uncertainty_budget": [{"source": "sampling", "u_nm": 0.3},
                                   {"source": "calibration", "u_nm": 0.6},
                                   {"source": "segmentation", "u_nm": 1.2},
                                   {"source": "selection_bias", "u_nm": 0.3},
                                   {"source": "diameter_definition", "u_nm": 2.0}]}


def test_rod_width_from_area_and_shape_budget():
    import math

    from particert.shape import rod_width, summarize

    # Spherocylinder 60 x 15: the area gives back the width exactly.
    a = 15 * 60 - (1 - math.pi / 4) * 15 * 15
    assert abs(rod_width(a, 60) - 15) < 1e-9
    assert abs(rod_width(900, 60, "flat") - 15) < 1e-9
    S = summarize(_rod_rows(40, 60, 15), _cert())["summary"]
    assert abs(S["rod_width_nm"]["mean"] - 15) < 0.5  # not the inflated Feret min
    u = S["uncertainty"]
    w = u["rod_width_nm"]
    src = {t["source"]: t["u"] for t in w["terms"]}
    # Edge terms move the outline by u/2 on each side: width moves by u.
    assert abs(src["segmentation"] - 1.2) < 1e-9
    assert abs(src["calibration"] - 0.02 * w["mean"]) < 1e-9
    assert abs(src["selection_bias"] - 0.3 / 30 * w["mean"]) < 1e-9
    assert "diameter_definition" not in src and "end_shape" in src and src["end_shape"] > 0
    assert w["U"] > 2 * 1.2 and 1.9 < w["k"] < 2.1
    assert "calibration" not in {t["source"] for t in u["rod_aspect_ratio"]["terms"]}
    # Too few particles: a mean without uncertainty.
    few = summarize(_rod_rows(3, 60, 15), _cert())["summary"]["uncertainty"]["rod_length_nm"]
    assert few["U"] is None and few["n"] == 3
    # Without the certificate, no uncertainty entry.
    assert "uncertainty" not in summarize(_rod_rows(10, 60, 15))["summary"]


def test_faceted_edge_budget_factor():
    import math

    from particert.shape import summarize

    s = 40.0
    rows = [{"ecd_nm": 2 * math.sqrt(math.sqrt(3) / 4 * s * s / math.pi), "feret_max_nm": s,
             "feret_min_nm": s * math.sqrt(3) / 2, "aspect_ratio": 2 / math.sqrt(3)}] * 10
    u = summarize(rows, _cert())["summary"]["uncertainty"]["edge_nm:triangle"]
    seg = {t["source"]: t["u"] for t in u["terms"]}["segmentation"]
    # Outline shift delta = 0.6 nm moves a triangle's edge (from the area) by 2 sqrt(3) delta.
    assert abs(seg - 2 * math.sqrt(3) * 0.6) < 1e-9 and abs(u["mean"] - s) < 1e-6


def test_manual_corrections(tmp_path):
    """Remove / join corrections change the result and are recorded."""
    import json

    import numpy as np
    from PIL import Image

    from particert import analyze

    rng = np.random.default_rng(5)
    yy, xx = np.mgrid[:300, :400]
    a = np.full((300, 400), 50.0)
    for i in range(4):
        for j in range(2):
            a[(yy - 60 - j * 90) ** 2 + (xx - 60 - i * 90) ** 2 < 225] = 200
    m = (yy - 240) ** 2 + (xx - 200) ** 2 < 225
    a[m] = 200
    a[m & (abs(xx - 200) <= 2)] = 50  # one disc broken in two
    a += rng.normal(0, 5, a.shape)
    p = tmp_path / "e.png"
    Image.fromarray(a.clip(0, 255).astype(np.uint8)).save(p)
    kw = dict(pixel_size_nm=1, selection_test=False, bootstrap=50)
    assert analyze(p, **kw).certificate["result"]["n_particles"] == 10
    reg = tmp_path / "r.json"
    reg.write_text(json.dumps({"e.png": {"remove": [[60, 60]], "join": [[190, 240, 210, 240]]}}))
    c = analyze(p, regions_file=str(reg), **kw).certificate
    assert c["result"]["n_particles"] == 8
    assert c["excluded"]["removed_by_hand"] == 1
    assert c["inputs"][0]["region"]["join"] == [[190, 240, 210, 240]]
    assert abs(c["result"]["mean_ecd_nm"] - 29.8) < 0.5


def _discs(shape, centres, r, lo, hi, noise, seed=1):
    import numpy as np

    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[: shape[0], : shape[1]]
    a = np.full(shape, float(lo))
    for cy, cx in centres:
        a[(yy - cy) ** 2 + (xx - cx) ** 2 < r * r] = hi
    return a + rng.normal(0, noise, shape)


def test_figure_frame_and_info_panel_are_removed(tmp_path):
    """A micrograph inside white page margins with a white text panel below
    gives the same result as the bare micrograph."""
    import numpy as np
    from PIL import Image, ImageDraw

    from particert import analyze

    cs = [(40 + 70 * j, 40 + 70 * i) for i in range(6) for j in range(4)]
    a = _discs((300, 440), cs, 14, 50, 200, 5).clip(0, 255).astype(np.uint8)
    Image.fromarray(a).save(tmp_path / "bare.png")
    fig = Image.new("L", (440 + 40, 300 + 100), 255)
    fig.paste(Image.fromarray(a), (25, 12))
    d = ImageDraw.Draw(fig)
    d.rectangle([25, 314, 465, 395], outline=0, width=2)
    d.text((40, 330), "Mag = 65.44 K X    EHT = 5.00 kV    WD = 5 mm", fill=0)
    d.line([60, 370, 120, 370], fill=0, width=3)
    fig.save(tmp_path / "fig.png")
    kw = dict(pixel_size_nm=1, selection_test=False, bootstrap=50)
    r0 = analyze(tmp_path / "bare.png", **kw).certificate
    r1 = analyze(tmp_path / "fig.png", **kw).certificate
    assert r1["result"]["n_particles"] == r0["result"]["n_particles"]
    assert abs(r1["result"]["mean_ecd_nm"] - r0["result"]["mean_ecd_nm"]) < 1e-6
    assert any("information panel" in n for n in r1["inputs"][0]["notes"])
    assert r1["inputs"][0]["region"]["auto_margins"] is True


def test_dense_packing_polarity_and_added_particle(tmp_path):
    """Dark discs covering most of the image are taken as the particles;
    a faint particle the threshold misses is measured once added by hand."""
    import json

    import numpy as np
    from PIL import Image

    from particert import analyze

    cs = [(20 + 36 * j + (18 if i % 2 else 0), 20 + 31 * i) for i in range(12) for j in range(9)]
    a = _discs((340, 400), [(y, x) for x, y in cs], 16, 200, 60, 6)
    Image.fromarray(a.clip(0, 255).astype(np.uint8)).save(tmp_path / "packed.png")
    c = analyze(tmp_path / "packed.png", pixel_size_nm=1, selection_test=False, bootstrap=50).certificate
    assert c["inputs"][0]["particles_bright"] is False
    assert abs(c["result"]["mean_ecd_nm"] - 32) < 2

    b = _discs((300, 400), [(60, 60), (60, 160), (60, 260), (150, 60), (150, 160), (150, 260)], 15, 60, 200, 4)
    yy, xx = np.mgrid[:300, :400]
    b[(yy - 240) ** 2 + (xx - 330) ** 2 < 225] += 15  # faint
    Image.fromarray(b.clip(0, 255).astype(np.uint8)).save(tmp_path / "faint.png")
    reg = tmp_path / "r.json"
    reg.write_text(json.dumps({"faint.png": {"add": [[330, 240, 22]]}}))
    kw = dict(pixel_size_nm=1, polarity="bright", selection_test=False, bootstrap=50)
    n0 = analyze(tmp_path / "faint.png", **kw).certificate["result"]["n_particles"]
    n1 = analyze(tmp_path / "faint.png", regions_file=str(reg), **kw).certificate["result"]["n_particles"]
    assert n1 == n0 + 1


def _write_gwy(path, z_m, xreal_m, title="Height"):
    import struct

    def obj(name, body):
        return name.encode() + b"\0" + struct.pack("<I", len(body)) + body

    def key(k, t):
        return k.encode() + b"\0" + t

    def unit(u):
        return obj("GwySIUnit", key("unitstr", b"s") + u.encode() + b"\0")

    h, w = z_m.shape
    f = (key("xres", b"i") + struct.pack("<i", w) + key("yres", b"i") + struct.pack("<i", h)
         + key("xreal", b"d") + struct.pack("<d", xreal_m) + key("yreal", b"d")
         + struct.pack("<d", xreal_m * h / w) + key("si_unit_xy", b"o") + unit("m")
         + key("si_unit_z", b"o") + unit("m") + key("data", b"D")
         + struct.pack("<I", z_m.size) + z_m.astype("<f8").tobytes())
    c = (key("/0/data/title", b"s") + title.encode() + b"\0"
         + key("/0/data", b"o") + obj("GwyDataField", f))
    open(path, "wb").write(b"GWYP" + obj("GwyContainer", c))


def _afm_spheres(seed=3):
    """30-nm spheres on a tilted, line-offset substrate (heights in nm),
    4 nm pixels, imaged with a 6 nm tip."""
    import numpy as np

    rng = np.random.default_rng(seed)
    h = w = 320
    px = 4.0
    yy, xx = np.mgrid[:h, :w] * px
    z = 0.003 * xx + 0.001 * yy + rng.normal(0, 0.5, h)[:, None]
    R, tip = 15.0, 6.0
    top = np.zeros((h, w))
    for i in range(5):
        for j in range(5):
            cx, cy = 120 + 240 * i, 120 + 240 * j
            r2 = (xx - cx) ** 2 + (yy - cy) ** 2
            Rt = R + tip
            top = np.maximum(top, np.where(r2 < Rt * Rt, R + np.sqrt(np.clip(Rt * Rt - r2, 0, None)) - tip, 0))
    return z + top + rng.normal(0, 0.1, (h, w)), px


def test_afm_native_file_heights(tmp_path):
    """A Gwyddion file gives the scale by itself, is levelled, and the
    particle heights are measured (true height 30 nm)."""
    import csv

    from particert import analyze

    z, px = _afm_spheres()
    _write_gwy(tmp_path / "s.gwy", z * 1e-9, z.shape[1] * px * 1e-9)
    r = analyze(tmp_path / "s.gwy", selection_test=False, bootstrap=50, out_dir=str(tmp_path / "o"))
    c = r.certificate
    assert c["inputs"][0]["pixel_size_nm"] == 4.0
    a = c["afm_height"]
    assert a["n_particles"] == 25
    assert abs(a["mean_height_nm"] - 30) < 0.5
    rows = list(csv.DictReader(open(tmp_path / "o" / "particles.csv")))
    assert all(abs(float(q["height_nm"]) - 30) < 1 for q in rows if q["included"] == "true")


def test_afm_colour_map_picture(tmp_path):
    """The same data saved as a jet-coloured picture with --afm give the
    same lateral size as the native file."""
    import numpy as np
    from PIL import Image

    from particert import analyze

    z, px = _afm_spheres()
    _write_gwy(tmp_path / "s.gwy", z * 1e-9, z.shape[1] * px * 1e-9)
    t = (z - z.min()) / (z.max() - z.min())
    jet = np.stack([np.clip(1.5 - np.abs(4 * t - k), 0, 1) for k in (3, 2, 1)], -1)
    Image.fromarray((jet * 255).round().astype(np.uint8)).save(tmp_path / "s.png")
    kw = dict(selection_test=False, bootstrap=50)
    c0 = analyze(tmp_path / "s.gwy", **kw).certificate
    c1 = analyze(tmp_path / "s.png", pixel_size_nm=px, afm=True, **kw).certificate
    assert any("'jet' colour map" in n for n in c1["inputs"][0]["notes"])
    assert c1["result"]["n_particles"] == c0["result"]["n_particles"]
    assert abs(c1["result"]["mean_ecd_nm"] / c0["result"]["mean_ecd_nm"] - 1) < 0.02
    assert "afm_height" not in c1


def test_cellpose_option_follows_installation(app, tmp_path, monkeypatch):
    monkeypatch.setattr(gui, "has_cellpose", lambda: False)
    assert b"const CP='0'==='1'" in call(app, f"/?t={app.token}", token=False)[1]
    p = tmp_path / "d.tif"
    disks(p, n=12, seed=4)
    f = upload(app, p)
    code, body, _ = call(app, "/api/run", body={"ids": [f["id"]], "params": {"segmenter": "cellpose"}})
    assert code == 400 and b"Cellpose is not installed" in body
    code, body, _ = call(app, "/api/run", body={"ids": [f["id"]], "params": {"segmenter": "magic"}})
    assert code == 400 and b"segmenter" in body
    monkeypatch.setattr(gui, "has_cellpose", lambda: True)
    assert b"const CP='1'==='1'" in call(app, f"/?t={app.token}", token=False)[1]


def test_zone_check_in_certificate_report_and_pdf(tmp_path):
    """A region holding only the small particles of an image is flagged as
    selective in the certificate, the report and the PDF."""
    import json

    import numpy as np
    from PIL import Image

    from particert import analyze, certificate_pdf, report

    left = [(y, x) for y in range(25, 300, 40) for x in range(25, 200, 40)]
    right = [(y, x) for y in range(30, 300, 60) for x in range(260, 480, 60)]
    a = np.maximum(_discs((320, 500), left, 7, 40, 200, 4, seed=2),
                   _discs((320, 500), right, 16, 40, 200, 4, seed=3))
    Image.fromarray(np.clip(a, 0, 255).astype(np.uint8)).save(tmp_path / "z.tif")
    reg = tmp_path / "regions.json"
    reg.write_text(json.dumps({"z.tif": {"crop": [0, 0, 215, 320]}}), encoding="utf-8")
    out = tmp_path / "out"
    res = analyze(tmp_path / "z.tif", out_dir=out, pixel_size_nm=1.0, regions_file=str(reg),
                  selection_test=False, bootstrap=200, save_masks=True)
    z = res.certificate["zone_check"]
    assert z["verdict"] == "selective", z
    assert z["mean_outside_nm"] > 1.8 * z["mean_inside_nm"]
    html = open(report(out, tmp_path / "z.tif"), encoding="utf-8").read()
    assert "Analysis region representative of its image" in html and '"zone"' in html
    certificate_pdf(out)
    off = analyze(tmp_path / "z.tif", pixel_size_nm=1.0, regions_file=str(reg), selection_test=False,
                  bootstrap=100, zone_check=False)
    assert "zone_check" not in off.certificate


def test_small_discs_are_round_or_unresolved_not_hexagons():
    import math

    from particert.shape import classify

    # Measured discs of D px sit ~(1.0, 1.4) / D below (1, 1); with the size
    # in pixels known they are still round, and below 12 px unresolved.
    for d in (14.0, 20.0, 40.0):
        w, r = 1 - 1.04 / d, 1 - 1.37 / d
        fmax = d / math.sqrt(r)
        assert classify(d, fmax, w * fmax, ecd_px=d)[0] == "round"
    assert classify(8.0, 8.5, 8.0, ecd_px=8.0)[0] == "unresolved"
    assert classify(8.0, 8.5, 8.0)[0] in ("round", "hexagon", "irregular")  # no pixel size: no shift


def test_trust_traffic_light():
    from particert.trust import trust

    base = {"result": {"n_particles": 200, "n_images": 4, "certified": True,
                       "statement": "Mean ECD = 30 nm"},
            "inputs": [{"file": "a.tif", "pixel_size_nm": 1.0, "scale_source": "FEI metadata (PixelWidth)"}],
            "excluded": {"aggregates": 5, "fragments": 0, "undetectable": 0, "background_texture": 0},
            "unresolved_aggregates": {"area_fraction": 0.02, "exceeded": False},
            "selection_test": {"capture_ratio_d90_d10": 1.05, "capture_ratio_ci95": [0.9, 1.2],
                               "size_selective": False},
            "monte_carlo_check": {"expanded_uncertainty_enlarged": False},
            "dominant_source": "segmentation", "warnings": []}
    rows = [{"image": "a.tif", "ecd_nm": "30", "feret_max_nm": "31", "feret_min_nm": "29.5",
             "included": "true"}] * 50
    t = trust(base, rows, {"counts": {"round": 50}})
    assert t["overall"] == "ok" and len(t["items"]) == 8, t
    assert all(i["q"]["es"] and i["a"]["es"] for i in t["items"])
    sel = dict(base, zone_check={"verdict": "selective", "n_inside": 40, "n_outside": 60,
                                 "mean_inside_nm": 14.0, "mean_outside_nm": 32.0})
    t = trust(sel, rows)
    z = next(i for i in t["items"] if i["id"] == "zone")
    assert t["overall"] == "problem" and z["level"] == "problem" and z["todo"]
    few = dict(base, result=dict(base["result"], n_images=1))
    few["inputs"] = [dict(base["inputs"][0], scale_source="user value (no metadata found)")]
    t = trust(few, rows)
    lv = {i["id"]: i["level"] for i in t["items"]}
    assert t["overall"] == "caution" and lv["scale"] == lv["sampling"] == "caution"
    tiny = [dict(r, ecd_nm="5", feret_max_nm="5.5", feret_min_nm="5") for r in rows]
    assert {i["id"]: i["level"] for i in trust(base, tiny)["items"]}["resolution"] == "problem"


def test_trust_does_not_answer_when_detection_failed():
    from particert.trust import trust

    c = {"result": {"n_particles": 11, "n_images": 1, "certified": False,
                    "statement": "NOT CERTIFIED (mostly unresolved aggregates). Mean ECD = 3687 nm"},
         "inputs": [{"file": "f.jpg", "pixel_size_nm": 463.0, "scale_source": "user value (no metadata found)"}],
         "excluded": {"aggregates": 84, "fragments": 45},
         "unresolved_aggregates": {"area_fraction": 0.98, "exceeded": True},
         "selection_test": {"capture_ratio_d90_d10": 1.24, "capture_ratio_ci95": [0.8, 1.9], "size_selective": False},
         "warnings": []}
    lv = {i["id"]: i["level"] for i in trust(c, [], {"counts": {"irregular": 1}})["items"]}
    assert lv["detection"] == "problem" and lv["selection"] == "caution" and lv["population"] == "caution"


def _bars(path):
    """Grid of tilted bars 7 px wide (anti-aliased) as a PNG."""
    import numpy as np
    from PIL import Image

    n = 360
    yy, xx = np.mgrid[:n, :n].astype(float)
    cov = np.zeros((n, n))
    for sy in range(4):
        for sx in range(4):
            px, py = xx + (sx + 0.5) / 4 - 0.5, yy + (sy + 0.5) / 4 - 0.5
            a = np.mod(py - 0.08 * px, 40.0)
            b = np.mod(px + 0.05 * py, 40.0)
            cov += ((np.abs(a - 20) <= 3.5) | (np.abs(b - 20) <= 3.5)) / 16
    Image.fromarray((30 + 170 * cov).astype(np.uint8)).save(path)
    return path


def test_fibre_mode_report_pdf_and_trust(tmp_path):
    import particert
    from particert.trust import trust

    # 2 nm per pixel: diameter 14 nm.
    f = _bars(tmp_path / "mat.png")
    out = tmp_path / "out"
    res = particert.analyze(f, out_dir=out, pixel_size_nm=2.0, fibres=True, save_masks=True, bootstrap=200)
    c = res.certificate
    assert c["mode"] == "fibres" and abs(res.mean_nm - 14.0) < 0.8, res.summary
    assert (out / "fibres.csv").exists() and not (out / "particles.csv").exists()
    import jsonschema

    schema = Path(__file__).resolve().parents[2] / "schema" / "fibre_certificate.schema.json"
    jsonschema.validate(c, json.loads(schema.read_text(encoding="utf-8")))
    t = trust(c)
    ids = [i["id"] for i in t["items"]]
    assert ids[0] == "detection" and "resolution" in ids and all(i["q"]["es"] for i in t["items"])
    html = open(particert.report(out, f), encoding="utf-8").read()
    assert "Fibre diameter report" in html and "Can I trust this result?" in html
    pdf = particert.certificate_pdf(out)
    from pypdf import PdfReader

    text = PdfReader(pdf).pages[0].extract_text()
    assert "Fibre diameter measurement report" in text and "mean fibre diameter" in text


def test_fibre_like_particle_run_is_flagged():
    from particert.trust import trust

    c = {"result": {"n_particles": 11, "n_images": 1, "certified": False,
                    "statement": "NOT CERTIFIED (mostly unresolved aggregates). Mean ECD = 3687 nm"},
         "inputs": [{"file": "f.jpg", "pixel_size_nm": 463.0, "scale_source": "user value (no metadata found)"}],
         "excluded": {"aggregates": 84}, "unresolved_aggregates": {"area_fraction": 0.98, "exceeded": True, "fibre_like": True},
         "warnings": ["the image looks like a mat of fibres or wires (11 % of it covered by fibre pieces): particle sizes do not describe it; "
                      "measure the fibre diameter instead (--fibres; app: kind of images Fibres)"]}
    det = trust(c)["items"][0]
    assert det["level"] == "problem" and "fibr" in det["todo"]["es"].lower(), det


def test_fibre_mode_in_the_app(app, tmp_path):
    f = upload(app, _bars(tmp_path / "mat.png"))
    params = {"pixel_size_nm": 2.0, "fibres": True, "selection_test": False, "bootstrap": 200}
    code, body, _ = call(app, "/api/run", body={"ids": [f["id"]], "params": params, "preview": True})
    j = json.loads(body)
    assert code == 200 and j["fibres"] and j["img"] and j["n"] >= 30 and abs(j["mean"] - 14) < 0.8, j.get("statement")
    code, body, _ = call(app, "/api/run", body={"ids": [f["id"]], "params": params})
    j = json.loads(body)
    assert code == 200 and j["trust"]["items"][0]["id"] == "detection"
    code, csvb, _ = call(app, f"/run/{j['run']}/fibres.csv?t={app.token}")
    assert code == 200 and csvb.startswith(b"image,fibre,")


def test_fibre_trust_flags_sparse_fibres():
    from particert.trust import trust

    c = {"mode": "fibres",
         "result": {"n_fibres": 45, "n_images": 1, "median_width_px": 6.1, "fibre_cover": 0.019, "certified": False,
                    "statement": "NOT CERTIFIED (few fibres found): ..."},
         "inputs": [{"file": "w.jpg", "pixel_size_nm": 1.0, "fibre_pieces": 120, "scale_source": "metadata"}],
         "excluded": {"too_few_profiles": 70, "thinner_than_blur": 0, "side_by_side": 5}, "warnings": []}
    det = trust(c)["items"][0]
    assert det["id"] == "detection" and det["level"] == "problem" and "haces" in det["todo"]["es"], det


def test_manual_mode_in_the_app(app, tmp_path):
    f = upload(app, _bars(tmp_path / "mat.png"))
    code, page, _ = call(app, f"/manual?t={app.token}", token=False)
    assert code == 200 and b"Medir a mano" in page
    lines = [[x, 12 + 0.08 * x, x, 28 + 0.08 * x] for x in range(30, 350, 10)]  # the bars are tilted
    code, body, _ = call(app, "/api/manual", body={"id": f["id"], "lines": lines, "pixel_size_nm": 2.0})
    j = json.loads(body)
    assert code == 200 and j["result"]["n"] >= 20 and abs(j["result"]["mean_nm"] - 14) < 1.5, j
    for name in ("report.html", "measurements.csv", "certificate.json"):
        assert call(app, f"/run/{j['run']}/{name}?t={app.token}")[0] == 200
    code, body, _ = call(app, "/api/manual", body={"id": f["id"], "tool": "areas", "points": [[40, 40]], "pixel_size_nm": 2.0})
    j = json.loads(body)
    assert code == 200 and j["mode"] == "areas" and j["result"]["n"] == 1, j
    assert b"<polygon" in call(app, f"/run/{j['run']}/report.html?t={app.token}")[1]


def test_points_placed_by_hand(app, tmp_path):
    body = {"kind": "distance", "points": [[0, 0], [30, 40]], "pixel_size_nm": 2.0}
    code, out, _ = call(app, "/api/points", body=body)
    assert code == 200 and json.loads(out)["values"][0]["value"] == 100.0
    assert call(app, "/api/points", body={**body, "pixel_size_nm": None})[0] == 400


def test_the_marked_scale_reaches_every_mode(app, tmp_path):
    f = upload(app, _bars(tmp_path / "mat.png"))
    base = {"id": f["id"], "pixel_size_nm": 2.0}
    for extra in ({"tool": "areas", "points": [[40, 40]]},
                  {"lines": [[x, 12 + 0.08 * x, x, 28 + 0.08 * x] for x in range(30, 350, 10)]}):
        u = []
        for rel in (None, 0.10):
            code, out, _ = call(app, "/api/manual", body={**base, **extra, "pixel_size_u": rel})
            assert code == 200, out
            u.append(json.loads(out)["result"]["expanded_uncertainty_nm"])
        assert u[1] > 1.1 * u[0], u  # object-to-object spread also enters
