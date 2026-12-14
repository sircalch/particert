"""Printable PDF certificate for a PartiCert run.

``certificate_pdf(out_dir)`` reads ``certificate.json`` from a PartiCert output
folder and writes ``certificate.pdf`` next to it: verdict, result, checks,
uncertainty budget, warnings and traceability (file hashes, parameters and
the result hash). Pure Python, no dependencies: it writes PDF 1.4 with the
standard Helvetica and Courier fonts, so it opens in any PDF reader and
prints on A4.
"""

from __future__ import annotations

import json
import os
import time
import zlib
from typing import Union

PathLike = Union[str, os.PathLike]

# Glyph widths (1/1000 em) of Helvetica (F1) and Helvetica-Bold (F2) for
# WinAnsi codes 32..255, from the Adobe Core 14 font metrics.
_W = {
    "F1": [278, 278, 355, 556, 556, 889, 667, 191, 333, 333, 389, 584, 278, 333, 278, 278, 556, 556, 556, 556, 556, 556, 556, 556, 556, 556, 278, 278, 584, 584, 584, 556, 1015, 667, 667, 722, 722, 667, 611, 778, 722, 278, 500, 667, 556, 833, 722, 778, 667, 778, 722, 667, 611, 722, 667, 944, 667, 667, 611, 278, 278, 278, 469, 556, 333, 556, 556, 500, 556, 556, 278, 556, 556, 222, 222, 500, 222, 833, 556, 556, 556, 556, 333, 500, 278, 556, 500, 722, 500, 500, 500, 334, 260, 334, 584, 556, 556, 556, 556, 556, 556, 1000, 556, 556, 556, 1000, 667, 333, 1000, 556, 611, 556, 556, 222, 222, 333, 333, 350, 556, 1000, 556, 1000, 500, 333, 944, 556, 500, 667, 278, 333, 556, 556, 556, 556, 260, 556, 333, 737, 370, 556, 584, 556, 737, 333, 400, 584, 333, 333, 333, 556, 537, 278, 333, 333, 365, 556, 556, 834, 556, 611, 667, 667, 667, 667, 667, 667, 1000, 722, 667, 667, 667, 667, 278, 278, 278, 278, 722, 722, 778, 778, 778, 778, 778, 584, 778, 722, 722, 722, 722, 667, 667, 611, 556, 556, 556, 556, 556, 556, 889, 500, 556, 556, 556, 556, 278, 278, 278, 278, 556, 556, 556, 556, 556, 556, 556, 584, 611, 556, 556, 556, 556, 500, 556, 500],
    "F2": [278, 333, 474, 556, 556, 889, 722, 238, 333, 333, 389, 584, 278, 333, 278, 278, 556, 556, 556, 556, 556, 556, 556, 556, 556, 556, 333, 333, 584, 584, 584, 611, 975, 722, 722, 722, 722, 667, 611, 778, 722, 278, 556, 722, 611, 833, 722, 778, 667, 778, 722, 667, 611, 722, 667, 944, 667, 667, 611, 333, 278, 333, 584, 556, 333, 556, 611, 556, 611, 556, 333, 611, 611, 278, 278, 556, 278, 889, 611, 611, 611, 611, 389, 556, 333, 611, 556, 778, 556, 556, 500, 389, 280, 389, 584, 556, 556, 556, 556, 556, 556, 1000, 556, 556, 556, 1000, 667, 333, 1000, 556, 611, 556, 556, 278, 278, 500, 500, 350, 556, 1000, 556, 1000, 556, 333, 944, 556, 500, 667, 278, 333, 556, 556, 556, 556, 280, 556, 333, 737, 370, 556, 584, 556, 737, 333, 400, 584, 333, 333, 333, 611, 556, 278, 333, 333, 365, 556, 556, 834, 556, 611, 722, 722, 722, 722, 722, 722, 1000, 722, 667, 667, 667, 667, 278, 278, 278, 278, 722, 722, 778, 778, 778, 778, 778, 584, 778, 722, 722, 722, 722, 667, 667, 611, 556, 556, 556, 556, 556, 556, 889, 556, 556, 556, 556, 556, 278, 278, 278, 278, 611, 611, 611, 611, 611, 611, 611, 584, 611, 611, 611, 611, 611, 556, 611, 556],
}
_SUBST = {"≈": "~", "σ": "sigma", "ν": "nu", "≥": ">=", "≤": "<=", "−": "-", "→": "->",
          "∝": "~", "√": "sqrt", "ₑ": "e", "₉₅": "95", "Δ": "delta", "∞": "inf", "‰": " per mille"}

PAGE_W, PAGE_H, MARGIN = 595.28, 841.89, 46.0
INK, MUTE, LINE = (0.08, 0.09, 0.12), (0.37, 0.42, 0.48), (0.86, 0.88, 0.91)
ACC, OK, NO = (0.06, 0.37, 0.45), (0.08, 0.50, 0.24), (0.71, 0.33, 0.04)
OK_BG, NO_BG, SOFT = (0.93, 0.99, 0.95), (1.0, 0.97, 0.90), (0.96, 0.97, 0.98)


def _clean(s: str) -> str:
    s = str(s)
    for a, b in _SUBST.items():
        s = s.replace(a, b)
    return s.encode("cp1252", errors="replace").decode("cp1252")


def _width(s: str, font: str, size: float) -> float:
    if font == "F3":
        return 0.6 * size * len(s)
    w = _W[font]
    return sum(w[b - 32] if 32 <= b < 256 else 556 for b in s.encode("cp1252", errors="replace")) * size / 1000.0


def _wrap(s: str, font: str, size: float, width: float) -> list[str]:
    out = []
    for para in _clean(s).split("\n"):
        line = ""
        for word in para.split(" "):
            cand = word if not line else line + " " + word
            if _width(cand, font, size) <= width or not line:
                line = cand
                # Hard-break a single word longer than the line (hashes, paths).
                while _width(line, font, size) > width and len(line) > 1:
                    k = len(line)
                    while k > 1 and _width(line[:k], font, size) > width:
                        k -= 1
                    out.append(line[:k])
                    line = line[k:]
            else:
                out.append(line)
                line = word
        out.append(line)
    return out


def _esc(s: str) -> bytes:
    b = _clean(s).encode("cp1252", errors="replace")
    return b.replace(b"\\", b"\\\\").replace(b"(", b"\\(").replace(b")", b"\\)")


class _Doc:
    def __init__(self, footer: str):
        self.pages: list[list[bytes]] = []
        self.footer = footer
        self.new_page()

    def new_page(self):
        self.ops: list[bytes] = []
        self.pages.append(self.ops)
        self.y = PAGE_H - MARGIN

    def need(self, h: float):
        if self.y - h < MARGIN + 24:
            self.new_page()

    # Drawing primitives (PDF user space: origin bottom-left).
    def text(self, x, y, s, font="F1", size=9.0, color=INK):
        self.ops.append(b"BT /%s %.2f Tf %.3f %.3f %.3f rg %.2f %.2f Td (" % (font.encode(), size, *color, x, y)
                        + _esc(s) + b") Tj ET")

    def text_right(self, xr, y, s, font="F1", size=9.0, color=INK):
        self.text(xr - _width(_clean(s), font, size), y, s, font, size, color)

    def rect(self, x, y, w, h, fill=None, stroke=None, lw=0.6):
        op = b"%.2f %.2f %.2f %.2f re" % (x, y, w, h)
        pre = b""
        if fill:
            pre += b"%.3f %.3f %.3f rg " % fill
        if stroke:
            pre += b"%.3f %.3f %.3f RG %.2f w " % (*stroke, lw)
        self.ops.append(pre + op + (b" B" if fill and stroke else b" f" if fill else b" S"))

    def line(self, x0, y0, x1, y1, color=LINE, lw=0.6):
        self.ops.append(b"%.3f %.3f %.3f RG %.2f w %.2f %.2f m %.2f %.2f l S" % (*color, lw, x0, y0, x1, y1))

    def para(self, s, x, width, font="F1", size=9.0, color=INK, lead=1.3):
        lines = _wrap(s, font, size, width)
        for ln in lines:
            self.need(size * lead)
            self.y -= size * lead
            self.text(x, self.y, ln, font, size, color)
        return len(lines)

    def heading(self, s):
        self.need(40)
        self.y -= 18
        self.text(MARGIN, self.y, s.upper(), "F2", 8.5, ACC)
        self.y -= 5
        self.line(MARGIN, self.y, PAGE_W - MARGIN, self.y, ACC, 0.8)
        self.y -= 2

    def build(self) -> bytes:
        n = len(self.pages)
        objs: list[bytes] = []
        objs.append(b"<< /Type /Catalog /Pages 2 0 R >>")
        kids = " ".join(f"{5 + 2 * i} 0 R" for i in range(n)).encode()
        objs.append(b"<< /Type /Pages /Kids [" + kids + b"] /Count %d >>" % n)
        fonts = (b"<< /F1 << /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >> "
                 b"/F2 << /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >> "
                 b"/F3 << /Type /Font /Subtype /Type1 /BaseFont /Courier /Encoding /WinAnsiEncoding >> >>")
        objs.append(fonts)
        objs.append(b"<< /Producer (PartiCert) /Title (PartiCert particle size certificate) >>")
        for i, ops in enumerate(self.pages):
            foot = [
                b"0.6 w %.3f %.3f %.3f RG %.2f %.2f m %.2f %.2f l S" % (*LINE, MARGIN, MARGIN + 14, PAGE_W - MARGIN, MARGIN + 14),
                b"BT /F1 7 Tf %.3f %.3f %.3f rg %.2f %.2f Td (" % (*MUTE, MARGIN, MARGIN + 4) + _esc(self.footer) + b") Tj ET",
            ]
            pg = f"page {i + 1} of {n}"
            foot.append(b"BT /F1 7 Tf %.3f %.3f %.3f rg %.2f %.2f Td (" % (*MUTE, PAGE_W - MARGIN - _width(pg, "F1", 7), MARGIN + 4)
                        + _esc(pg) + b") Tj ET")
            stream = zlib.compress(b"\n".join(ops + foot))
            objs.append(b"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 %.2f %.2f] /Resources << /Font 3 0 R >> /Contents %d 0 R >>"
                        % (PAGE_W, PAGE_H, 6 + 2 * i))
            objs.append(b"<< /Length %d /Filter /FlateDecode >>\nstream\n" % len(stream) + stream + b"\nendstream")
        out = bytearray(b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n")
        offs = []
        for k, o in enumerate(objs, 1):
            offs.append(len(out))
            out += b"%d 0 obj\n" % k + o + b"\nendobj\n"
        xref = len(out)
        out += b"xref\n0 %d\n0000000000 65535 f \n" % (len(objs) + 1)
        for o in offs:
            out += b"%010d 00000 n \n" % o
        out += b"trailer\n<< /Size %d /Root 1 0 R /Info 4 0 R >>\nstartxref\n%d\n%%%%EOF\n" % (len(objs) + 1, xref)
        return bytes(out)


def _f(x, d=1):
    return f"{x:.{d}f}"


def _sig(x, n=3):
    if x is None:
        return "-"
    if x == 0:
        return "0"
    from math import floor, log10
    d = max(0, n - 1 - floor(log10(abs(x))))
    return f"{x:.{min(d, 6)}f}"


_WHY = {
    "size-selective capture": "The segmentation captures particles of some sizes more readily than others (spike-in test), "
                              "so the mean of the captured particles is biased. A range for the population mean is stated instead.",
    "mostly unresolved aggregates": "Most of the detected foreground lies in aggregates that could not be separated and measured, "
                                    "so the measured particles cannot be shown to represent the sample. No interval is claimed.",
    "too few particles": "Too few particles were measured for a reliable sampling uncertainty. The mean is shown, but no interval is claimed.",
    "incomplete uncertainty budget": "At least one uncertainty source could not be evaluated, so the stated U covers only part of the budget.",
}


def certificate_pdf(out_dir: PathLike, pdf_path: PathLike | None = None, title: str | None = None) -> str:
    """Write ``certificate.pdf`` for the PartiCert results in ``out_dir``.

    Returns the path of the PDF file.
    """
    out_dir = os.fspath(out_dir)
    with open(os.path.join(out_dir, "certificate.json"), encoding="utf-8") as f:
        c = json.load(f)
    R = c["result"]
    certified = R.get("certified", True) is not False
    st = R.get("statement", "")
    reason = st[st.index("(") + 1: st.index(")")] if st.startswith("NOT CERTIFIED (") else ""
    when = time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime(c.get("generated_unix_time", time.time())))
    doc = _Doc(f"PartiCert {c.get('version', '')} · result hash {c.get('result_hash', '')}")
    W = PAGE_W - 2 * MARGIN
    x0 = MARGIN

    # Header.
    doc.y -= 4
    doc.text(x0, doc.y, "PARTICERT · PARTICLE SIZE CERTIFICATE", "F2", 8, ACC)
    doc.text_right(PAGE_W - MARGIN, doc.y, f"PartiCert {c.get('version', '')}", "F1", 8, MUTE)
    doc.y -= 20
    doc.text(x0, doc.y, title or "Particle size from electron micrographs", "F2", 17)
    doc.text_right(PAGE_W - MARGIN, doc.y, when, "F1", 8, MUTE)
    doc.y -= 9
    doc.line(x0, doc.y, PAGE_W - MARGIN, doc.y, INK, 1.2)

    # Verdict box.
    if certified:
        big = f"{_f(R['mean_ecd_nm'])} nm ± {_f(R['expanded_uncertainty_nm'])} nm"
        sub = f"U, k = {_f(R['coverage_factor'], 2)}, approx. 95 % coverage · relative U {_f(R['relative_expanded_uncertainty_percent'])} %"
        expl = "Measurand: " + c.get("measurand", "")
    elif R.get("population_mean_range_nm"):
        lo, hi = R["population_mean_range_nm"]
        big = f"{_f(lo)} - {_f(hi)} nm"
        sub = f"estimated range of the population mean · captured particles {_f(R['mean_ecd_nm'])} nm"
        expl = reason[:1].upper() + reason[1:] + ". " + _WHY.get(reason, "")
    else:
        big = f"{_f(R['mean_ecd_nm'])} nm"
        sub = "mean ECD of the measured particles · no interval claimed"
        expl = reason[:1].upper() + reason[1:] + ". " + _WHY.get(reason, "")
    tx, tw = x0 + 112, W - 126
    lines = _wrap(expl, "F1", 8.5, tw)
    bh = 58 + 11 * len(lines)
    doc.y -= 14
    top = doc.y
    col, bg = (OK, OK_BG) if certified else (NO, NO_BG)
    doc.rect(x0, top - bh, W, bh, fill=bg, stroke=col, lw=1.0)
    doc.rect(x0 + 12, top - 44, 88, 30, fill=col)
    if certified:
        doc.text(x0 + 56 - _width("CERTIFIED", "F2", 10) / 2, top - 33, "CERTIFIED", "F2", 10, (1, 1, 1))
    else:
        doc.text(x0 + 56 - _width("NOT", "F2", 9.5) / 2, top - 27, "NOT", "F2", 9.5, (1, 1, 1))
        doc.text(x0 + 56 - _width("CERTIFIED", "F2", 9.5) / 2, top - 38, "CERTIFIED", "F2", 9.5, (1, 1, 1))
    doc.text(tx, top - 30, big, "F2", 20)
    doc.text(tx, top - 44, sub, "F1", 8.5, MUTE)
    yy = top - 58
    for ln in lines:
        doc.text(tx, yy, ln, "F1", 8.5, col if not certified else MUTE)
        yy -= 11
    doc.y = top - bh

    # Key figures.
    nu = R.get("effective_degrees_of_freedom")
    kp = [(str(R["n_particles"]), "particles measured"), (str(R["n_images"]), "image(s)"),
          (_f(R["coverage_factor"], 2), "coverage factor k"),
          ("inf" if not nu else "> 10 000" if nu > 1e4 else str(round(nu)), "effective dof"),
          (_sig(R["combined_standard_uncertainty_nm"]) + " nm", "std. uncertainty uc"),
          (c.get("dominant_source", "").replace("_", " "), "dominant source")]
    doc.y -= 10
    bw = (W - 5 * 6) / 6
    for i, (v, lab) in enumerate(kp):
        bx = x0 + i * (bw + 6)
        doc.rect(bx, doc.y - 34, bw, 34, fill=SOFT, stroke=LINE)
        doc.text(bx + 7, doc.y - 15, v, "F2", 10.5 if len(v) < 14 else 8.5)
        doc.text(bx + 7, doc.y - 27, lab, "F1", 7, MUTE)
    doc.y -= 34

    # Statement.
    doc.heading("Statement")
    doc.para(st, x0, W, "F1", 9)

    # Checks.
    doc.heading("Checks")
    checks = []
    mc = c.get("monte_carlo_check")
    if mc:
        a, b = mc["interval_95_nm"]
        checks.append((mc.get("gum_interval_covers", True), "Monte Carlo check (JCGM 101)",
                       f"{mc['draws']:,} draws: 95 % interval {_f(a)}-{_f(b)} nm "
                       + ("lies inside mean ± U" if mc.get("gum_interval_covers") else "is not inside mean ± U")
                       + ("; U was enlarged to cover it." if mc.get("expanded_uncertainty_enlarged") else ".")))
    s = c.get("selection_test")
    if s:
        lo, hi = s["capture_ratio_ci95"]
        checks.append((not s["size_selective"], "Size-selection test",
                       f"Capture ratio D90/D10 = {_f(s['capture_ratio_d90_d10'], 2)} (95 % {_f(lo, 2)}-{_f(hi, 2)}), "
                       f"{s['n_spikes']} spikes: " + ("size-selective capture." if s["size_selective"]
                                                       else "no size selection beyond the 1.5 limit.")))
    else:
        checks.append((None, "Size-selection test", "Not run: external segmentation (--masks)."
                       if c.get("parameters", {}).get("external_masks") else "Not run (switched off)."))
    ua = c.get("unresolved_aggregates")
    if ua:
        checks.append((not ua["exceeded"], "Unresolved aggregates",
                       f"{_f(100 * ua['area_fraction'])} % of the foreground area lies in aggregates that were not measured "
                       f"(limit {round(100 * ua['max_area_fraction'])} %)."))
    checks.append((R.get("budget_complete", True), "Uncertainty budget",
                   f"All {len(c['uncertainty_budget'])} sources evaluated." if R.get("budget_complete", True)
                   else "Incomplete: see warnings."))
    rec = c.get("recommendation", {})
    checks.append((R["n_particles"] >= 30, "Number of particles",
                   f"{R['n_particles']} measured (at least 30 needed; about {rec.get('particles_needed', '-')} for "
                   f"{rec.get('target_relative_sampling_u_percent', 1)} % sampling uncertainty)."))
    for ok, name, txt in checks:
        lines = _wrap(txt, "F1", 8.5, W - 165)
        h = 4 + 11 * len(lines)
        doc.need(h + 4)
        doc.y -= 4
        colr = OK if ok else NO if ok is False else MUTE
        doc.rect(x0, doc.y - 9, 7, 7, fill=colr)
        doc.text(x0 + 13, doc.y - 8.5, name, "F2", 8.5)
        yy = doc.y - 8.5
        for ln in lines:
            doc.text(x0 + 165, yy, ln, "F1", 8.5, MUTE)
            yy -= 11
        doc.y -= h

    # Budget.
    doc.heading("Uncertainty budget (GUM, combined in quadrature)" if certified else
                "Uncertainty budget of the measured particles (not a certified interval)")
    cols = [x0, x0 + 300, x0 + 330, x0 + 385, x0 + 425]
    doc.need(16)
    doc.y -= 12
    for xx, hd in zip(cols, ["Source and basis", "Type", "u (nm)", "Share", ""]):
        if hd in ("u (nm)", "Share"):
            doc.text_right(xx + 36, doc.y, hd, "F2", 7.5, MUTE)
        else:
            doc.text(xx, doc.y, hd, "F2", 7.5, MUTE)
    doc.y -= 4
    doc.line(x0, doc.y, PAGE_W - MARGIN, doc.y)
    maxc = max([b["contribution_percent"] for b in c["uncertainty_budget"]] + [1e-9])
    dom = c.get("dominant_source")
    for b in c["uncertainty_budget"]:
        basis = _wrap(b.get("basis", ""), "F1", 7, 290)
        h = 13 + 9 * len(basis)
        doc.need(h)
        doc.y -= 11
        font = "F2" if b["source"] == dom else "F1"
        doc.text(x0, doc.y, b["source"].replace("_", " "), font, 8.5)
        doc.text(cols[1], doc.y, b.get("type", ""), "F1", 8.5)
        doc.text_right(cols[2] + 36, doc.y, _sig(b["u_nm"]), font, 8.5)
        doc.text_right(cols[3] + 36, doc.y, _f(b["contribution_percent"]) + " %", font, 8.5)
        bwid = max(1.0, (PAGE_W - MARGIN - cols[4]) * b["contribution_percent"] / maxc)
        doc.rect(cols[4], doc.y - 0.5, bwid, 6, fill=NO if b["source"] == dom else ACC)
        yy = doc.y
        for ln in basis:
            yy -= 9
            doc.text(x0 + 6, yy, ln, "F1", 7, MUTE)
        doc.y = yy - 2
        doc.line(x0, doc.y, PAGE_W - MARGIN, doc.y)
    for lab, v in [("combined standard uncertainty uc", R["combined_standard_uncertainty_nm"]),
                   (f"expanded uncertainty U = k · uc (k = {_f(R['coverage_factor'], 2)})", R["expanded_uncertainty_nm"])]:
        doc.need(14)
        doc.y -= 12
        doc.text(x0, doc.y, lab, "F2", 8.5)
        doc.text_right(cols[2] + 36, doc.y, _sig(v), "F2", 8.5)
    doc.y -= 4

    # Warnings.
    doc.heading("Warnings")
    ws = c.get("warnings", []) or ["none"]
    for w in ws:
        lines = _wrap(w, "F1", 8.5, W - 12)
        doc.need(11 * len(lines) + 3)
        doc.y -= 3
        doc.text(x0, doc.y - 8.5, "-", "F1", 8.5, MUTE)
        for ln in lines:
            doc.y -= 11
            doc.text(x0 + 10, doc.y + 2.5, ln, "F1", 8.5)

    # Traceability.
    doc.heading("Traceability")
    ex = c.get("excluded", {})
    doc.para("Objects left out of the mean: " + ", ".join(f"{k.replace('_', ' ')} {v}" for k, v in ex.items())
             + f". Effective blur sigma (median): {_f(c.get('resolution', {}).get('effective_blur_sigma_px_median', 0), 2)} px.",
             x0, W, "F1", 8.5, MUTE)
    for inp in c["inputs"]:
        doc.need(34)
        doc.y -= 13
        doc.text(x0, doc.y, inp["file"], "F2", 8.5)
        doc.text_right(PAGE_W - MARGIN, doc.y,
                       f"pixel {_sig(inp.get('pixel_size_nm'), 4)} nm · {inp.get('width_px')}×{inp.get('height_px_analyzed')} px · "
                       f"{inp.get('particles_included', '')} measured", "F1", 8, MUTE)
        doc.para("scale: " + str(inp.get("scale_source", "")), x0 + 6, W - 6, "F1", 7.5, MUTE, 1.25)
        doc.para("SHA-256 " + inp.get("sha256", ""), x0 + 6, W - 6, "F3", 7, MUTE, 1.25)
    doc.need(30)
    doc.y -= 8
    params = c.get("parameters", {})
    doc.para("Parameters: " + "; ".join(f"{k} = {json.dumps(v)}" for k, v in params.items()), x0, W, "F1", 7.5, MUTE, 1.3)
    doc.y -= 6
    doc.para("Result hash (SHA-256 of inputs, parameters and results):", x0, W, "F2", 8)
    doc.para(c.get("result_hash", ""), x0, W, "F3", 8)
    doc.para(f"Re-running PartiCert {c.get('version', '')} on the same image files with the same parameters reproduces this hash. "
             "The full machine-readable record is certificate.json; every particle is listed in particles.csv.",
             x0, W, "F1", 7.5, MUTE)

    pdf_path = os.fspath(pdf_path) if pdf_path else os.path.join(out_dir, "certificate.pdf")
    with open(pdf_path, "wb") as f:
        f.write(doc.build())
    return pdf_path
