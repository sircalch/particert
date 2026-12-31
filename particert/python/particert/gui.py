"""PartiCert app: choose images, check the detection and get the certificate
from a page in the web browser, without the command line.

Start it with ``particert-gui`` (or ``python -m particert.gui``). Everything
runs on this computer: the page talks to a small server bound to 127.0.0.1
on a free port, protected by a random per-session token; images are copied
to a temporary folder that is deleted when the app stops.

Needs numpy and Pillow (``pip install "particert[gui]"``).
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import os
import re
import secrets
import shutil
import sys
import tempfile
import threading
import time
import traceback
import webbrowser
import zipfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, urlparse

from .manual_es import spanish

MAX_UPLOAD_BYTES = 4 * 1024 ** 3
IDLE_EXIT_S = 240
IMAGE_EXT = (".tif", ".tiff", ".dm3", ".dm4", ".png", ".jpg", ".jpeg", ".bmp", ".gif", ".webp",
             ".gwy", ".ibw", ".spm")


def _is_image_name(name: str) -> bool:
    """Known extension, or a numbered one (Bruker Nanoscope .001, .002 ...)."""
    ext = os.path.splitext(name)[1].lower()
    return name.lower().endswith(IMAGE_EXT) or (len(ext) > 1 and ext[1:].isdigit())
RUN_FILES = {
    "report.html": "text/html; charset=utf-8",
    "certificate.pdf": "application/pdf",
    "regions.json": "application/json",
    "certificate.json": "application/json",
    "particles.csv": "text/csv; charset=utf-8",
    "fibres.csv": "text/csv; charset=utf-8",
    "measurements.csv": "text/csv; charset=utf-8",
    "summary.txt": "text/plain; charset=utf-8",
}
# Settings the page may pass to analyze(); anything else is ignored.
ALLOWED = {
    "pixel_size_nm": float, "polarity": str, "sigma": float, "min_area_px": int,
    "cal_rel_u": float, "segmentation_u": float, "edge_level": float, "edge_level_u": float,
    "texture_filter": bool, "small_object_check": bool, "crop_bottom": int, "bootstrap": int,
    "seed": int, "split_touching": bool, "selection_test": bool, "afm": bool, "fibres": bool, "support": bool, "auto_support": bool,
    "segmenter": str,
}


def has_cellpose() -> bool:
    """True if the optional Cellpose segmenter can be used (particert[cellpose])."""
    import importlib.util

    return importlib.util.find_spec("cellpose") is not None


def _safe_name(name: str) -> str:
    name = os.path.basename(name.replace("\\", "/")).strip()
    name = re.sub(r"[^\w.\- ()]", "_", name)
    return name[:180] or "image.tif"


def _clean_params(raw: dict) -> dict:
    out = {}
    for k, v in (raw or {}).items():
        if k not in ALLOWED or v is None or v == "":
            continue
        t = ALLOWED[k]
        try:
            out[k] = (v if isinstance(v, bool) else str(v).lower() in ("1", "true", "yes", "on")) if t is bool else t(v)
        except (TypeError, ValueError):
            raise ValueError(f"invalid value for {k}: {v!r}")
    if out.get("polarity") not in (None, "auto", "bright", "dark"):
        raise ValueError("polarity must be auto, bright or dark")
    if out.get("segmenter") not in (None, "particert", "cellpose"):
        raise ValueError("segmenter must be particert or cellpose")
    if out.get("segmenter") == "cellpose" and not has_cellpose():
        raise ValueError('Cellpose is not installed: pip install "particert[cellpose]"')
    return out


class App:
    def __init__(self, root: str):
        self.root = root
        self.token = secrets.token_urlsafe(24)
        self.files: dict[str, dict] = {}
        self.runs: dict[str, str] = {}
        self.lock = threading.Lock()
        self.busy = False
        self.server: ThreadingHTTPServer | None = None
        self.last_seen = time.monotonic()

    # -- images -----------------------------------------------------------
    def add_image(self, name: str, src) -> dict:
        from .report import _png_b64, display8, load_gray

        name = _safe_name(name)
        if not _is_image_name(name):
            raise ValueError(f"{name}: not an image PartiCert reads (TIFF, DM3, DM4, PNG, JPEG, BMP, GIF, WebP, AFM .gwy/.ibw/.spm)")
        with self.lock:
            if any(f["name"] == name for f in self.files.values()):
                raise ValueError(f"{name} is already loaded")
            fid = secrets.token_hex(6)
        folder = os.path.join(self.root, "in", fid)
        os.makedirs(folder)
        path = os.path.join(folder, name)
        with open(path, "wb") as f:
            shutil.copyfileobj(src, f, 1 << 20)
        try:
            a, px = load_gray(path)
        except Exception as e:
            shutil.rmtree(folder, ignore_errors=True)
            raise ValueError(f"{name}: {e}") from None
        h, w = a.shape
        thumb = display8(a)
        thumb.thumbnail((320, 320))
        full = load_gray(path, 0, False)[0]
        h_full = full.shape[0]
        try:
            from .panels import find_panels

            n_panels = len(find_panels(full))
        except Exception:
            n_panels = 1
        info = {"n_panels": n_panels,"id": fid, "name": name, "w": w, "h": h, "h_full": h_full, "px": px, "path": path, "region": None,
                "thumb": _png_b64(thumb), "bytes": os.path.getsize(path)}
        with self.lock:
            self.files[fid] = info
        return {k: v for k, v in info.items() if k != "path"}

    def full_image(self, fid: str, in_region: bool = False) -> dict:
        """The whole image (data bar included, for the scale-bar tool) as a
        PNG at most 2400 px wide, with the original size."""
        from PIL import Image

        from .report import _png_b64, display8, load_gray

        with self.lock:
            info = self.files.get(fid)
        if not info:
            raise ValueError("unknown image")
        a, _ = load_gray(info["path"], 0, False)
        crop = (info.get("region") or {}).get("crop")
        if in_region and crop:
            x0, y0, x1, y1 = crop
            a = a[y0:y1, x0:x1]
        h, w = a.shape
        img = display8(a)
        if w > 2400:
            img = img.resize((2400, max(1, round(h * 2400 / w))), Image.LANCZOS)
        return {"w": w, "h": h, "png": _png_b64(img)}

    def set_region(self, fid: str, body: dict) -> dict:
        """Update the analysis region of an image with the keys present in
        body: "crop" (rectangle or None), "exclude" (rectangles), "pixel_size_nm"
        (the image's own pixel size, e.g. from its scale bar, or None) and the
        manual corrections "remove" ([x, y] points), "cut" and "join"
        ([x0, y0, x1, y1] lines). Rectangles [x0, y0, x1, y1] and all
        coordinates in pixels of the stored image."""
        with self.lock:
            info = self.files.get(fid)
        if not info:
            raise ValueError("unknown image")
        W, H = info["w"], info["h_full"]

        def rect(r):
            if not (isinstance(r, (list, tuple)) and len(r) == 4):
                raise ValueError("a rectangle is [x0, y0, x1, y1]")
            x0, y0, x1, y1 = (int(round(float(v))) for v in r)
            x0, x1 = sorted((max(0, x0), min(W, x1)))
            y0, y1 = sorted((max(0, y0), min(H, y1)))
            if x1 - x0 < 3 or y1 - y0 < 3:
                raise ValueError("rectangle too small")
            return [x0, y0, x1, y1]

        def nums(v, k):
            if not (isinstance(v, (list, tuple)) and len(v) == k):
                raise ValueError(f"expected {k} numbers")
            out = [round(float(x), 1) for x in v]
            if not all(-1 <= out[m] <= (W if m % 2 == 0 else H) + 1 for m in range(k)):
                raise ValueError("point outside the image")
            return out

        reg = dict(info.get("region") or {})
        if "crop" in body:
            c = rect(body["crop"]) if body["crop"] else None
            if c and (c[2] - c[0] < 16 or c[3] - c[1] < 16):
                raise ValueError("the analysis region must be at least 16 x 16 pixels")
            reg["crop"] = c
        if "exclude" in body:
            reg["exclude"] = [rect(r) for r in (body["exclude"] or [])][:50]
        if "pixel_size_nm" in body:
            px = body["pixel_size_nm"]
            if px in (None, ""):
                reg.pop("pixel_size_nm", None)
            else:
                px = float(px)
                if not (0 < px < 1e9):
                    raise ValueError("pixel size must be positive")
                reg["pixel_size_nm"] = px
        for key, k in (("add", 3), ("remove", 2), ("cut", 4), ("join", 4)):
            if key in body:
                reg[key] = [nums(v, k) for v in (body[key] or [])][:500]
        reg.setdefault("crop", None)
        reg.setdefault("exclude", [])
        used = reg["crop"] or reg["exclude"] or reg.get("pixel_size_nm") or any(reg.get(k) for k in ("add", "remove", "cut", "join"))
        reg = reg if used else None
        with self.lock:
            info["region"] = reg
        return {"id": fid, "region": reg}

    def split_panels(self, fid: str) -> dict:
        """Split a composite figure into one entry per panel (each its own
        file copy with the panel as analysis region). Returns the new
        entries, or none if the image has a single panel."""
        from .panels import find_panels
        from .report import _png_b64, display8, load_gray

        with self.lock:
            info = self.files.get(fid)
        if not info:
            raise ValueError("unknown image")
        a, _ = load_gray(info["path"], 0, False)
        rects = find_panels(a)
        if len(rects) < 2:
            return {"panels": []}
        stem, ext = os.path.splitext(info["name"])
        new = []
        for k, r in enumerate(rects, 1):
            pid = secrets.token_hex(6)
            name = _safe_name(f"{stem}_panel{k}{ext}")
            folder = os.path.join(self.root, "in", pid)
            os.makedirs(folder)
            path = os.path.join(folder, name)
            shutil.copyfile(info["path"], path)
            x0, y0, x1, y1 = r
            thumb = display8(a[y0:y1, x0:x1])
            thumb.thumbnail((320, 320))
            e = dict(info, id=pid, name=name, path=path, thumb=_png_b64(thumb),
                     region={"crop": r, "exclude": []}, panel=[x1 - x0, y1 - y0])
            new.append(e)
        with self.lock:
            for e in new:
                self.files[e["id"]] = e
        self.remove_image(fid)
        return {"panels": [{k: v for k, v in e.items() if k != "path"} for e in new]}

    def remove_image(self, fid: str):
        with self.lock:
            info = self.files.pop(fid, None)
        if info:
            shutil.rmtree(os.path.dirname(info["path"]), ignore_errors=True)

    def manual(self, body: dict) -> dict:
        """Measure the lines the user drew or the objects clicked (particert.manual)."""
        from .manual import measure_areas, measure_lines, report_html, write

        with self.lock:
            info = self.files.get(str(body.get("id", "")))
        if not info:
            raise ValueError("unknown image")
        px = body.get("pixel_size_nm")
        px = float(px) if px else None
        rel = body.get("pixel_size_u")  # from the user's marking of the scale bar
        more = {"pixel_size_u": min(max(float(rel), 0.0), 0.5)} if rel else {}
        if body.get("tool") == "threshold":
            from .threshold import measure_threshold

            def num(key, default, lo, hi):
                v = body.get(key)
                return default if v in (None, "") else min(max(float(v), lo), hi)

            level = body.get("level")
            cert = measure_threshold(
                info["path"], px, level=None if level in (None, "") else min(max(float(level), 0.0), 255.0),
                bright={"bright": True, "dark": False}.get(body.get("side")),
                min_area_px=int(num("min_area", 20, 4, 1e9)), max_area_px=int(num("max_area", 0, 0, 1e9)),
                min_circularity=num("min_circ", 0.0, 0.0, 1.0), exclude_edges=bool(body.get("exclude_edges", True)),
                fill_holes=bool(body.get("fill_holes", True)), watershed=bool(body.get("watershed", False)), **more)
        elif body.get("tool") == "areas":
            points = [[float(v) for v in pt] for pt in body.get("points", [])][:2000]
            if not points or any(len(pt) != 2 for pt in points):
                raise ValueError("click inside at least one object")
            shape = body.get("shape") if body.get("shape") in ("auto", "any", "round") else "auto"
            edge = 0.2 if body.get("edge_level") == 0.2 else 0.5
            if body.get("grains"):
                from .grains import measure_grains

                cert = measure_grains(info["path"], points, px, **more)
            elif body.get("cellpose") and has_cellpose():
                from .cellpose_click import measure_areas_cellpose

                cert = measure_areas_cellpose(info["path"], points, px, shape=shape, edge_level=edge, **more)
            else:
                cert = measure_areas(info["path"], points, px, shape=shape, edge_level=edge, **more)
        else:
            lines = [[float(v) for v in ln] for ln in body.get("lines", [])][:2000]
            if not lines or any(len(ln) != 4 for ln in lines):
                raise ValueError("draw at least one line")
            cert = measure_lines(info["path"], lines, px, across=bool(body.get("across", True)),
                                 snap=bool(body.get("snap", True)),
                                 what="width" if body.get("across", True) else "distance",
                                 edge_level=0.2 if body.get("edge_level") == 0.2 else 0.5, **more)
        rid = secrets.token_hex(6)
        out = os.path.join(self.root, "runs", rid)
        write(cert, out)
        with open(os.path.join(out, "report.html"), "w", encoding="utf-8") as f:
            f.write(report_html(cert, info["path"]))
        self.runs[rid] = out
        return {"run": rid, **cert, "warnings_es": [spanish(w) or w for w in cert["warnings"]]}

    def points(self, body: dict) -> dict:
        """A value from points the user placed, without any snapping (particert.points)."""
        from .points import measure_points

        pts = [[float(v) for v in pt] for pt in body.get("points", [])][:2000]
        px = body.get("pixel_size_nm")
        if not px:
            raise ValueError("pixel size unknown: set the scale first")
        u = body.get("point_u_px")
        rel = body.get("pixel_size_u")
        more = {"pixel_size_u": float(rel)} if rel else {}
        return measure_points(str(body.get("kind", "")), pts, float(px), point_u_px=float(u) if u else 1.0, **more)

    def bar(self, body: dict) -> dict:
        """Length in pixels of the scale bar the user traced."""
        from .manual import scale_bar
        from .report import load_gray

        with self.lock:
            info = self.files.get(str(body.get("id", "")))
        line = [float(v) for v in body.get("line", [])]
        if not info or len(line) != 4:
            raise ValueError("trace along the scale bar")
        return scale_bar(load_gray(info["path"], 0, False)[0], *line)

    # -- analysis ---------------------------------------------------------
    def run(self, ids: list, params: dict, preview: bool, title: str) -> dict:
        from . import analyze, certificate_pdf, report
        from .report import _label_png, _png_b64, display8, load_gray

        with self.lock:
            if self.busy:
                raise ValueError("an analysis is already running")
            chosen = [self.files[i] for i in ids if i in self.files]
            paths = [f["path"] for f in chosen]
            regions = {f["name"]: f["region"] for f in chosen if f.get("region")}
            self.busy = True
        try:
            if not paths:
                raise ValueError("no images selected")
            p = _clean_params(params)
            if preview:
                paths = paths[:1]
                p.update(selection_test=False, bootstrap=200, small_object_check=False)
            rid = secrets.token_hex(6)
            out = os.path.join(self.root, "runs", rid)
            if regions:
                os.makedirs(out, exist_ok=True)
                p["regions_file"] = os.path.join(out, "regions.json")
                with open(p["regions_file"], "w", encoding="utf-8") as f:
                    json.dump(regions, f, indent=1)
            t0 = time.perf_counter()
            res = analyze(paths, out_dir=out, save_masks=True, **p)
            seconds = time.perf_counter() - t0
            cert = res.certificate
            r = cert["result"]
            from .shape import summarize
            from .trust import trust

            prow = list(csv.DictReader(res.particles_csv.splitlines()))
            fib = cert.get("mode") == "fibres"
            tr = trust(cert) if fib else trust(cert, prow, summarize([x for x in prow if x["included"] == "true"])["summary"])
            base = {"statement": r.get("statement", ""), "n": r.get("n_fibres") if fib else r.get("n_particles"),
                    "mean": r.get("mean_diameter_nm") if fib else r.get("mean_ecd_nm"), "U": r.get("expanded_uncertainty_nm"),
                    "fibres": fib,
                    "certified": r.get("certified", False), "seconds": round(seconds, 1),
                    "k": r.get("coverage_factor"),
                    "warnings": cert.get("warnings", []),
                    "trust": tr}
            if preview:
                inp = cert["inputs"][0]
                stem = os.path.splitext(inp["file"])[0]
                from PIL import Image
                import numpy as np

                labels = np.asarray(Image.open(os.path.join(out, f"{stem}_labels.tif")))
                h, w = labels.shape
                if fib:
                    # Preview of the fibre mode: the image with the centrelines
                    # found and the measured pieces marked.
                    a, _ = load_gray(paths[0], p.get("crop_bottom", 0))
                    x0, y0 = ((inp.get("region") or {}).get("crop") or [0, 0])[:2]
                    g = np.asarray(display8(a[y0:y0 + h, x0:x0 + w]).convert("RGB")).astype(float) * 0.8
                    g[labels > 0] = (70, 140, 255)
                    rad = max(2, w // 200)
                    for row in prow:
                        cx, cy = int(float(row["x_px"])), int(float(row["y_px"]))
                        col = (255, 204, 0) if row["included"] == "true" else (255, 64, 64)
                        g[max(cy - rad, 0):cy + rad + 1, max(cx - rad, 0):cx + rad + 1] = col
                    shutil.rmtree(out, ignore_errors=True)
                    base.update(img=_png_b64(Image.fromarray(g.clip(0, 255).astype("uint8"))), w=w, h=h, off=[x0, y0],
                                px=inp.get("pixel_size_nm"), scale=inp.get("scale_source", ""),
                                notes=inp.get("notes", []))
                    return base
                a, _ = load_gray(paths[0], p.get("crop_bottom", 0))
                x0, y0 = ((inp.get("region") or {}).get("crop") or [0, 0])[:2]
                a = a[y0:, x0:]
                parts = {}
                rows = csv.DictReader(io.StringIO(res.particles_csv))
                for row in rows:
                    st = ("included" if row["included"] == "true" else
                          "border" if row["touches_border"] == "true" else
                          "aggregate" if row["aggregate"] == "true" else
                          "fragment" if row.get("fragment") == "true" else "excluded")
                    parts[row["label"]] = {"s": st, "ecd": float(row["ecd_nm"])}
                shutil.rmtree(out, ignore_errors=True)
                base.update(img=_png_b64(display8(a[:h, :w])), lab=_label_png(labels), w=w, h=h, off=[x0, y0],
                            parts=parts, px=inp.get("pixel_size_nm"), scale=inp.get("scale_source", ""),
                            notes=inp.get("notes", []))
                return base
            report(out, paths, title=title or None)
            certificate_pdf(out, title=title or None)
            with open(os.path.join(out, "summary.txt"), "w", encoding="utf-8") as f:
                f.write(res.summary)
            with self.lock:
                self.runs[rid] = out
            base.update(run=rid, summary=res.summary)
            return base
        finally:
            with self.lock:
                self.busy = False

    def zip_run(self, rid: str) -> bytes:
        out = self.runs[rid]
        buf = io.BytesIO()
        with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
            for name in RUN_FILES:
                fp = os.path.join(out, name)
                if os.path.exists(fp):
                    z.write(fp, name)
        return buf.getvalue()


def _handler(app: App):
    class H(BaseHTTPRequestHandler):
        server_version = "PartiCert"

        def log_message(self, *a):  # quiet console
            pass

        # -- helpers ------------------------------------------------------
        def _host_ok(self) -> bool:
            port = self.server.server_address[1]
            return self.headers.get("Host", "") in (f"127.0.0.1:{port}", f"localhost:{port}")

        def _token_ok(self, q) -> bool:
            tok = self.headers.get("X-PartiCert-Token") or (q.get("t") or [""])[0]
            return secrets.compare_digest(tok, app.token)

        def _send(self, code: int, body: bytes, ctype: str, extra=None):
            self.send_response(code)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Referrer-Policy", "no-referrer")
            for k, v in (extra or {}).items():
                self.send_header(k, v)
            self.end_headers()
            self.wfile.write(body)

        def _json(self, code: int, obj):
            self._send(code, json.dumps(obj).encode(), "application/json")

        def _guard(self):
            u = urlparse(self.path)
            q = parse_qs(u.query)
            if not self._host_ok():
                self._send(403, b"forbidden", "text/plain")
                return None
            return u, q

        # -- routes ------------------------------------------------------
        def do_GET(self):
            g = self._guard()
            if not g:
                return
            u, q = g
            if u.path == "/":
                if not self._token_ok(q):
                    self._send(403, b"Open the address printed by particert-gui.", "text/plain")
                    return
                from ._gui_page import PAGE
                from . import __version__

                page = (PAGE.replace("__TOKEN__", app.token).replace("__VERSION__", __version__)
                        .replace("__CELLPOSE__", "1" if has_cellpose() else "0"))
                self._send(200, page.encode("utf-8"), "text/html; charset=utf-8",
                           {"Content-Security-Policy": "default-src 'self' 'unsafe-inline' data: blob:; frame-ancestors 'self'"})
                return
            if not self._token_ok(q):
                self._send(403, b"forbidden", "text/plain")
                return
            app.last_seen = time.monotonic()
            if u.path == "/manual":
                from ._manual_page import PAGE as MANUAL

                self._send(200, MANUAL.replace("__TOKEN__", app.token)
                           .replace("__CELLPOSE__", "1" if has_cellpose() else "0").encode("utf-8"), "text/html; charset=utf-8",
                           {"Content-Security-Policy": "default-src 'self' 'unsafe-inline' data: blob:; frame-ancestors 'self'"})
                return
            if u.path == "/api/image":
                try:
                    self._json(200, app.full_image((q.get("id") or [""])[0], (q.get("crop") or ["0"])[0] == "1"))
                except ValueError as e:
                    self._json(400, {"error": str(e), "error_es": spanish(str(e))})
                return
            if u.path == "/api/files":
                with app.lock:
                    lst = [{k: v for k, v in f.items() if k != "path"} for f in app.files.values()]
                self._json(200, lst)
                return
            m = re.fullmatch(r"/run/([0-9a-f]{12})/([\w.]+)", u.path)
            if m and m.group(1) in app.runs:
                rid, name = m.groups()
                if name == "results.zip":
                    self._send(200, app.zip_run(rid), "application/zip",
                               {"Content-Disposition": 'attachment; filename="particert_results.zip"'})
                    return
                if name in RUN_FILES:
                    fp = os.path.join(app.runs[rid], name)
                    if os.path.exists(fp):
                        with open(fp, "rb") as f:
                            body = f.read()
                        extra = {} if name == "report.html" else {"Content-Disposition": f'attachment; filename="{name}"'}
                        self._send(200, body, RUN_FILES[name], extra)
                        return
            self._send(404, b"not found", "text/plain")

        def do_POST(self):
            g = self._guard()
            if not g:
                return
            u, q = g
            if not self._token_ok(q):
                self._send(403, b"forbidden", "text/plain")
                return
            app.last_seen = time.monotonic()
            n = int(self.headers.get("Content-Length") or 0)
            if n > MAX_UPLOAD_BYTES:
                self._json(413, {"error": "file too large", "error_es": spanish("file too large")})
                return
            try:
                if u.path == "/api/upload":
                    name = (q.get("name") or ["image.tif"])[0]
                    data = _Limited(self.rfile, n)
                    try:
                        added = app.add_image(name, data)
                    finally:  # a rejected file is read to its end too, or the browser never sees the answer
                        while data.read(1 << 20):
                            pass
                    self._json(200, added)
                    return
                body = json.loads(self.rfile.read(n) or b"{}")
                if u.path == "/api/points":
                    self._json(200, app.points(body))
                elif u.path == "/api/scalebar":
                    self._json(200, app.bar(body))
                elif u.path == "/api/manual":
                    self._json(200, app.manual(body))
                elif u.path == "/api/region":
                    self._json(200, app.set_region(str(body.get("id", "")),
                                                   {k: v for k, v in body.items() if k != "id"}))
                elif u.path == "/api/panels":
                    self._json(200, app.split_panels(str(body.get("id", ""))))
                elif u.path == "/api/ping":
                    self._json(200, {"ok": True})
                elif u.path == "/api/remove":
                    app.remove_image(str(body.get("id", "")))
                    self._json(200, {"ok": True})
                elif u.path == "/api/run":
                    self._json(200, app.run(list(body.get("ids", [])), body.get("params", {}),
                                            bool(body.get("preview")), str(body.get("title", ""))[:200]))
                elif u.path == "/api/quit":
                    self._json(200, {"ok": True})
                    threading.Thread(target=app.server.shutdown, daemon=True).start()
                else:
                    self._json(404, {"error": "not found"})
            except ValueError as e:
                self._json(400, {"error": str(e), "error_es": spanish(str(e))})
            except Exception as e:  # report, keep serving
                traceback.print_exc()
                self._json(500, {"error": f"{type(e).__name__}: {e}"})

    return H


class _Limited(io.RawIOBase):
    """Read at most n bytes from a stream (the request body)."""

    def __init__(self, f, n: int):
        self.f, self.left = f, n

    def readable(self):
        return True

    def readinto(self, b):
        if self.left <= 0:
            return 0
        k = self.f.readinto(memoryview(b)[: min(len(b), self.left)])
        self.left -= k or 0
        return k or 0

    def read(self, size=-1):
        if self.left <= 0:
            return b""
        size = self.left if size < 0 else min(size, self.left)
        data = self.f.read(size)
        self.left -= len(data)
        return data


def main(argv=None):
    ap = argparse.ArgumentParser(prog="particert-gui", description="PartiCert app in the web browser.")
    ap.add_argument("--port", type=int, default=0, help="port (default: any free port)")
    ap.add_argument("--no-browser", action="store_true", help="do not open the browser")
    ap.add_argument("--exit-when-closed", action="store_true",
                    help="stop when no page has been open for a few minutes (standalone app)")
    a = ap.parse_args(argv)
    try:
        import numpy  # noqa: F401
        import PIL  # noqa: F401
    except ImportError:
        sys.exit('The PartiCert app needs numpy and Pillow: pip install "particert[gui]"')
    root = tempfile.mkdtemp(prefix="particert_app_")
    app = App(root)
    app.server = ThreadingHTTPServer(("127.0.0.1", a.port), _handler(app))
    url = f"http://127.0.0.1:{app.server.server_address[1]}/?t={app.token}"
    print(f"PartiCert app running at\n  {url}\nClose this window or press Ctrl+C to stop.", flush=True)
    if not a.no_browser:
        threading.Timer(0.3, lambda: webbrowser.open(url)).start()
    if a.exit_when_closed:
        def watch():
            # The page pings every 20 s; background tabs may be throttled to
            # one ping a minute, so allow a few minutes of silence.
            while True:
                time.sleep(10)
                if not app.busy and time.monotonic() - app.last_seen > IDLE_EXIT_S:
                    app.server.shutdown()
                    return
        threading.Thread(target=watch, daemon=True).start()
    try:
        app.server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        app.server.server_close()
        shutil.rmtree(root, ignore_errors=True)


if __name__ == "__main__":
    main()
