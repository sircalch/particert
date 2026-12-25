"""Measure a known image with a running PartiCert app and check the answers.

    python smoke_test.py http://127.0.0.1:PORT/?t=TOKEN

The image is drawn here (nine dark disks, 60 px across, at 2 nm per pixel), so
every expected value is known. It is sent through the same requests the pages
make: upload, click on objects, draw lines, threshold, download the files.
Exits with an error message on the first wrong answer."""

import io
import json
import sys
import urllib.request
from urllib.parse import parse_qs, urlparse

import numpy as np
from PIL import Image

PX_NM, D_PX = 2.0, 60
D_NM = D_PX * PX_NM
CENTRES = [(x, y) for y in (80, 200, 320) for x in (80, 200, 320)]
BACKGROUND = (140, 140)


def image() -> bytes:
    n, s = 400, 4
    yy, xx = (np.mgrid[:n * s, :n * s] + 0.5) / s - 0.5
    disks = np.zeros(yy.shape, bool)
    for x, y in CENTRES:
        disks |= (xx - x) ** 2 + (yy - y) ** 2 <= (D_PX / 2) ** 2
    cover = disks.reshape(n, s, n, s).mean(axis=(1, 3))
    noise = np.random.default_rng(1).normal(0, 4, (n, n))
    a = np.clip(180 - 120 * cover + noise, 0, 255).astype(np.uint8)
    buf = io.BytesIO()
    Image.fromarray(a).save(buf, "TIFF")
    return buf.getvalue()


def main(url: str):
    u = urlparse(url)
    base, token = f"{u.scheme}://{u.netloc}", parse_qs(u.query)["t"][0]

    def call(path, data=None) -> bytes:
        req = urllib.request.Request(base + path, data=data, headers={"X-PartiCert-Token": token})
        with urllib.request.urlopen(req, timeout=300) as r:
            return r.read()

    def post(path, body):
        return json.loads(call(path, json.dumps(body).encode()))

    def check(label, cert, n, tolerance_nm):
        r = cert["result"]
        print(f"{label}: N = {r['n']}, mean {r['mean_nm']:.2f} nm, U {r['expanded_uncertainty_nm']:.2f} nm")
        if r["n"] != n or abs(r["mean_nm"] - D_NM) > tolerance_nm:
            sys.exit(f"{label}: expected N = {n} and {D_NM} ± {tolerance_nm} nm")

    for page in (f"/?t={token}", f"/manual?t={token}"):
        if b"PartiCert" not in call(page):
            sys.exit(f"{page}: not the PartiCert page")

    fid = json.loads(call("/api/upload?name=disks.tif", image()))["id"]
    common = {"id": fid, "pixel_size_nm": PX_NM}

    areas = post("/api/manual", {**common, "tool": "areas", "points": [*CENTRES, BACKGROUND]})
    check("click on objects", areas, 9, 2.0)  # the background click must add nothing

    lines = [[x - 34, y, x + 34, y] for x, y in CENTRES]
    check("lines", post("/api/manual", {**common, "tool": "lines", "lines": lines}), 9, 2.0)

    check("threshold", post("/api/manual", {**common, "tool": "threshold"}), 9, 2.0)

    for name in ("report.html", "measurements.csv", "certificate.json"):
        if not call(f"/run/{areas['run']}/{name}?t={token}"):
            sys.exit(f"{name}: empty")
    print("smoke test passed")


if __name__ == "__main__":
    main(sys.argv[1])
