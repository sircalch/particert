"""Printable PDF certificate for a PartiCert run.

``certificate_pdf(out_dir)`` reads ``certificate.json`` from a PartiCert output
folder and writes ``certificate.pdf`` next to it: verdict, result, checks,
uncertainty budget, warnings and traceability (file hashes, parameters and
the result hash). Pure Python, no dependencies: it writes PDF 1.4 with the
standard Helvetica and Courier fonts, so it opens in any PDF reader and
prints on A4.
"""

from __future__ import annotations

import csv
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

PAGE_W, PAGE_H, MARGIN = 595.28, 841.89, 56.0
INK, MUTE, LINE = (0.0, 0.0, 0.0), (0.33, 0.33, 0.33), (0.55, 0.55, 0.55)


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
        self.need(44)
        self.y -= 20
        self.text(MARGIN, self.y, s, "F2", 10.5)
        self.y -= 4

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
    if abs(x) < 1e-3:
        return "< 0.001"
    from math import floor, log10
    d = max(0, n - 1 - floor(log10(abs(x))))
    return f"{x:.{min(d, 6)}f}"


_REASON = {
    "size-selective capture": "the image analysis captures particles of some sizes more readily than others "
                              "(spike-in recovery test), so the measured particles are a biased sample of the population",
    "mostly unresolved aggregates": "most of the detected foreground area lies in aggregates that could not be separated "
                                    "and measured, so the measured particles cannot be shown to represent the sample",
    "too few particles": "fewer than 30 particles were measured, too few for a reliable evaluation of the sampling uncertainty",
    "incomplete uncertainty budget": "at least one component of the uncertainty budget could not be evaluated",
    "composite figure": "the image is a figure with several panels (white or black gutters across it), which may have "
                        "different scales, plots or text; each micrograph must be measured on its own",
    "two size populations": "the measured objects fall in two groups of very different size (for example one large "
                            "particle with small specks of dust or texture), so one mean describes neither",
}


def certificate_pdf(out_dir: PathLike, pdf_path: PathLike | None = None, title: str | None = None) -> str:
    """Write ``certificate.pdf`` for the PartiCert results in ``out_dir``.

    ``title`` names the item measured (sample description). Returns the
    path of the PDF file.
    """
    out_dir = os.fspath(out_dir)
    with open(os.path.join(out_dir, "certificate.json"), encoding="utf-8") as f:
        c = json.load(f)
    R = c["result"]
    fib = c.get("mode") == "fibres"
    if fib:
        # Fibre mode: same layout, its own quantities.
        R = dict(R, mean_ecd_nm=R.get("mean_diameter_nm"), n_particles=R.get("n_fibres", 0))
    Q = "mean fibre diameter" if fib else "mean ECD"
    NOUN = "fibre pieces" if fib else "particles"
    certified = R.get("certified", True) is not False
    st = R.get("statement", "")
    reason = st[st.index("(") + 1: st.index(")")] if st.startswith("NOT CERTIFIED (") else ""
    when = time.strftime("%Y-%m-%d", time.gmtime(c.get("generated_unix_time", time.time())))
    rid = c.get("result_hash", "")[:12].upper()
    ver = c.get("version", "")
    doc = _Doc(f"Report {rid} · PartiCert {ver}")
    W = PAGE_W - 2 * MARGIN
    x0, xr = MARGIN, PAGE_W - MARGIN

    def row(label, value, font="F1", lw=120, size=9.0):
        lines = _wrap(value, font, size, W - lw)
        doc.need(12 * len(lines) + 4)
        doc.y -= 12
        doc.text(x0, doc.y, label, "F1", size, MUTE)
        for i, ln in enumerate(lines):
            if i:
                doc.y -= 12
            doc.text(x0 + lw, doc.y, ln, font, size)
        doc.y -= 3

    # Title block.
    doc.y -= 6
    doc.text(x0, doc.y, "Fibre diameter measurement report" if fib else "Particle size measurement report", "F2", 15)
    doc.text_right(xr, doc.y, f"Report {rid}", "F1", 9)
    doc.y -= 14
    doc.text(x0, doc.y, "Mean fibre diameter from electron micrographs" if fib else
             "Mean equivalent circular diameter from electron micrographs", "F1", 9.5, MUTE)
    doc.text_right(xr, doc.y, when, "F1", 9, MUTE)
    doc.y -= 10
    doc.line(x0, doc.y, xr, doc.y, INK, 0.8)
    doc.y -= 4

    files = [i["file"] for i in c["inputs"]]
    flist = ", ".join(files[:4]) + (f" and {len(files) - 4} more" if len(files) > 4 else "")
    row("Item", title or "not specified")
    row("Images", f"{len(files)} ({flist})")
    row("Measurand", c.get("measurand", "")[:1].upper() + c.get("measurand", "")[1:])
    pm = c.get("parameters", {})
    seg = ("fibre centrelines from the image ridges, diameter from cross profiles" if fib
           else f"segmentation by {pm['external_masks_source']}" if pm.get("external_masks_source")
           else "external segmentation supplied by the user" if pm.get("external_masks")
           else "automatic segmentation with separation of touching particles")
    row("Method", f"Image analysis with PartiCert {ver}: {seg}; {'fibre' if fib else 'particle'} edge at {round(100 * c.get('parameters', {}).get('edge_level', 0.5))} % of the local contrast; "
                  + ("uncertainty evaluated according to JCGM 100:2008 (GUM)." if fib else
                     "uncertainty evaluated according to JCGM 100:2008 (GUM) and checked by Monte Carlo "
                     "propagation according to JCGM 101:2008."))
    row("Result status", "Certified: an uncertainty statement is issued." if certified
        else f"Not certified ({reason}): no uncertainty statement is issued.", "F2")
    doc.y -= 2
    doc.line(x0, doc.y, xr, doc.y, INK, 0.5)

    # 1 Result.
    doc.heading("1  Result")
    if certified:
        doc.need(30)
        doc.y -= 18
        doc.text(x0 + 20, doc.y, f"{Q}  =  ( {_f(R['mean_ecd_nm'], 2)}  ±  {_f(R['expanded_uncertainty_nm'], 2)} )  nm", "F2", 12)
        doc.y -= 6
        k = R["coverage_factor"]
        doc.para(f"The reported expanded uncertainty of measurement is stated as the standard uncertainty of measurement "
                 f"multiplied by the coverage factor k = {_f(k, 2)}, which for a t-distribution with "
                 f"{'more than 10 000' if not R.get('effective_degrees_of_freedom') or R['effective_degrees_of_freedom'] > 1e4 else round(R['effective_degrees_of_freedom'])} "
                 f"effective degrees of freedom corresponds to a coverage probability of approximately 95 %. "
                 f"N = {R['n_particles']} {NOUN} were measured in {R['n_images']} image(s).", x0, W, "F1", 9)
    else:
        doc.need(30)
        doc.y -= 18
        if R.get("population_mean_range_nm"):
            lo, hi = R["population_mean_range_nm"]
            doc.text(x0 + 20, doc.y, f"population mean ECD between  {_f(lo, 1)}  and  {_f(hi, 1)}  nm", "F2", 12)
            doc.y -= 6
            doc.para(f"No uncertainty statement is issued because {_REASON.get(reason, reason)}. The range above is "
                     f"bounded by the raw and the capture-weighted means, each ± its expanded uncertainty without the "
                     f"selection term. Mean ECD of the {R['n_particles']} measured particles: {_f(R['mean_ecd_nm'], 2)} nm.",
                     x0, W, "F1", 9)
        else:
            doc.text(x0 + 20, doc.y, f"{Q} of the measured {NOUN}  =  {_f(R['mean_ecd_nm'], 2)}  nm", "F2", 12)
            doc.y -= 6
            doc.para(f"No uncertainty statement is issued because {_REASON.get(reason, reason)}. The value above "
                     f"describes the {R['n_particles']} measured {NOUN} only and is not a result for the sample.",
                     x0, W, "F1", 9)

    # Can I trust this result? (plain-language traffic light)
    from .shape import summarize
    from .trust import trust

    rows = []
    pcsv = os.path.join(out_dir, "particles.csv")
    if os.path.exists(pcsv) and not fib:
        with open(pcsv, encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
    T = trust(c, rows, summarize([r for r in rows if r.get("included") == "true"])["summary"])
    TL = {"ok": ("OK", (0.10, 0.50, 0.22)), "caution": ("Caution", (0.60, 0.40, 0.0)),
          "problem": ("Problem", (0.71, 0.14, 0.09))}
    doc.need(40)
    doc.y -= 18
    lab, col = TL[T["overall"]]
    doc.rect(x0, doc.y - 1, 7, 7, fill=col)
    doc.text(x0 + 11, doc.y, f"Can I trust this result?  {lab}: {T['headline']['en']}", "F2", 9.5)
    doc.y -= 4
    for it in T["items"]:
        lab, col = TL[it["level"]]
        body = f"{it['q']['en']} {it['a']['en']}" + (f" What to do: {it['todo']['en']}" if it["todo"] else "")
        lines = _wrap(body, "F1", 8.5, W - 70)
        doc.need(11 * len(lines) + 3)
        doc.y -= 11
        doc.rect(x0, doc.y - 0.5, 6, 6, fill=col)
        doc.text(x0 + 10, doc.y, lab, "F2", 8.5, col)
        for k, ln in enumerate(lines):
            if k:
                doc.y -= 11
            doc.text(x0 + 70, doc.y, ln, "F1", 8.5)
    doc.y -= 4

    # 2 Uncertainty budget.
    doc.heading("2  Uncertainty budget" if certified else "2  Uncertainty budget (for information only)")
    cx = [x0, x0 + 18, x0 + 300, x0 + 340, x0 + 410, xr]
    doc.need(20)
    doc.y -= 12
    doc.line(x0, doc.y + 9, xr, doc.y + 9, INK, 0.5)
    for xx, hd, right in [(cx[0], "No.", False), (cx[1], "Component", False), (cx[2], "Type", False),
                          (cx[3] + 50, "u / nm", True), (cx[4] + 60, "Contribution", True)]:
        (doc.text_right if right else doc.text)(xx, doc.y, hd, "F2", 8.5)
    doc.y -= 4
    doc.line(x0, doc.y, xr, doc.y, INK, 0.5)
    for i, b in enumerate(c["uncertainty_budget"], 1):
        basis = _wrap(b.get("basis", ""), "F1", 7.5, cx[2] - cx[1] - 6)
        doc.need(12 + 9 * len(basis))
        doc.y -= 11
        doc.text(cx[0], doc.y, str(i), "F1", 8.5)
        doc.text(cx[1], doc.y, b["source"].replace("_", " "), "F1", 8.5)
        doc.text(cx[2], doc.y, b.get("type", ""), "F1", 8.5)
        doc.text_right(cx[3] + 50, doc.y, _sig(b["u_nm"]), "F1", 8.5)
        doc.text_right(cx[4] + 60, doc.y, _f(b["contribution_percent"]) + " %", "F1", 8.5)
        for ln in basis:
            doc.y -= 9
            doc.text(cx[1], doc.y, ln, "F1", 7.5, MUTE)
        doc.y -= 3
    doc.line(x0, doc.y, xr, doc.y, INK, 0.5)
    for lab, v in [("Combined standard uncertainty  uc", _sig(R["combined_standard_uncertainty_nm"]) + " nm"),
                   ("Coverage factor  k", _f(R["coverage_factor"], 2)),
                   ("Expanded uncertainty  U = k uc", _sig(R["expanded_uncertainty_nm"]) + " nm")]:
        doc.need(13)
        doc.y -= 12
        doc.text(cx[1], doc.y, lab, "F1", 8.5)
        doc.text_right(cx[3] + 50, doc.y, v, "F1", 8.5)
    doc.y -= 4
    doc.line(x0, doc.y, xr, doc.y, INK, 0.5)
    doc.para("Components are combined in quadrature. Contribution: share of the combined variance. Type B components "
             "with a rectangular distribution are converted with 1/sqrt(3). The coverage factor is t95 of the effective "
             "degrees of freedom (Welch-Satterthwaite) and is never taken below 2.", x0, W, "F1", 7.5, MUTE)

    # 3 Validity checks.
    doc.heading("3  Validity checks")
    checks = []
    mc = c.get("monte_carlo_check")
    if mc:
        a, b = mc["interval_95_nm"]
        checks.append(("Monte Carlo propagation (JCGM 101)", "MC 95 % interval within mean ± U",
                       f"{_f(a, 2)} to {_f(b, 2)} nm" + (" (U enlarged)" if mc.get("expanded_uncertainty_enlarged") else ""),
                       "passed" if mc.get("gum_interval_covers", True) else "not passed"))
    s = c.get("selection_test")
    if s:
        lo, hi = s["capture_ratio_ci95"]
        checks.append(("Size-selective capture (spike-in)", "capture ratio D90/D10 <= 1.5 or 95 % CI includes 1",
                       f"{_f(s['capture_ratio_d90_d10'], 2)} (95 % CI {_f(lo, 2)} to {_f(hi, 2)})",
                       "not passed" if s["size_selective"] else "passed"))
    else:
        checks.append(("Size-selective capture (spike-in)", "-", "not run", "not applicable"))
    z = c.get("zone_check")
    if z:
        verdict = {"consistent": "passed", "differs_slightly": "passed (small difference)",
                   "selective": "not passed", "not_checked": "not applicable"}.get(z["verdict"], z["verdict"])
        obs = (f"{z['n_outside']} particles outside: too few" if z["verdict"] == "not_checked" else
               f"outside {_f(z['mean_outside_nm'], 2)} nm (n = {z['n_outside']}) vs inside "
               f"{_f(z['mean_inside_nm'], 2)} nm (n = {z['n_inside']}); {_f(abs(z['z']))} u")
        checks.append(("Analysis region representative", "outside mean within 2 u, or difference <= U", obs, verdict))
    ua = c.get("unresolved_aggregates")
    if ua:
        checks.append(("Unresolved aggregates", f"area fraction <= {round(100 * ua['max_area_fraction'])} %",
                       f"{_f(100 * ua['area_fraction'])} %", "not passed" if ua["exceeded"] else "passed"))
    checks.append(("Uncertainty budget", "all components evaluated",
                   f"{len(c['uncertainty_budget'])} components", "passed" if R.get("budget_complete", True) else "not passed"))
    checks.append((f"Number of {NOUN}", "N >= 30", str(R["n_particles"]), "passed" if R["n_particles"] >= 30 else "not passed"))
    if fib:
        mw = R.get("median_width_px")
        checks.append(("Fibre width in the image", "median >= 3 px (>= 6 px advised)", f"{_f(mw)} px" if mw else "-",
                       "passed" if mw and mw >= 3 else "not passed"))
    ck = [x0, x0 + 165, x0 + 330, xr]
    doc.need(20)
    doc.y -= 12
    doc.line(x0, doc.y + 9, xr, doc.y + 9, INK, 0.5)
    for xx, hd in zip(ck[:3], ["Check", "Criterion", "Value"]):
        doc.text(xx, doc.y, hd, "F2", 8.5)
    doc.text_right(xr, doc.y, "Outcome", "F2", 8.5)
    doc.y -= 4
    doc.line(x0, doc.y, xr, doc.y, INK, 0.5)
    for name, crit, val, out in checks:
        cl = _wrap(crit, "F1", 8.5, ck[2] - ck[1] - 8)
        doc.need(12 * len(cl) + 2)
        doc.y -= 11
        doc.text(ck[0], doc.y, name, "F1", 8.5)
        doc.text(ck[2], doc.y, val, "F1", 8.5)
        doc.text_right(xr, doc.y, out, "F2" if out == "not passed" else "F1", 8.5)
        for j, ln in enumerate(cl):
            doc.text(ck[1], doc.y - 11 * j, ln, "F1", 8.5)
        doc.y -= 11 * (len(cl) - 1) + 2
    doc.line(x0, doc.y, xr, doc.y, INK, 0.5)

    # 4 Size distribution.
    nd = c.get("distribution_nm", {}).get("nominal", {}) if not fib else dict(c.get("distribution_nm", {}), geometric_sd=float("nan"))
    doc.heading(f"4  Size distribution of the measured {NOUN}")
    items = [("N", str(R["n_particles"])), ("median", _f(nd.get("median", 0)) + " nm"), ("D10", _f(nd.get("d10", 0)) + " nm"),
             ("D90", _f(nd.get("d90", 0)) + " nm"), ("standard deviation", _f(nd.get("sd", 0)) + " nm"),
             ("geometric standard deviation", _f(nd.get("geometric_sd", 0), 3))]
    if fib:
        items = items[:-1]
    for j in range(0, len(items), 2):
        doc.need(13)
        doc.y -= 12
        for k2, (lab, v) in enumerate(items[j:j + 2]):
            bx = x0 + k2 * (W / 2)
            doc.text(bx, doc.y, lab, "F1", 8.5, MUTE)
            doc.text_right(bx + W / 2 - 20, doc.y, v, "F1", 8.5)
    ex = c.get("excluded", {})
    doc.y -= 4
    doc.para("Objects not measured: " + ", ".join(f"{k.replace('_', ' ')} {v}" for k, v in ex.items())
             + (". Each fibre piece runs between two crossings; a long fibre gives several pieces." if fib else
                ". Particles cut by the image border are excluded and the mean is corrected for their loss (Miles-Lantuejoul)."),
             x0, W, "F1", 8, MUTE)

    # 5 Remarks.
    doc.heading("5  Remarks")
    for i, w in enumerate(c.get("warnings", []) or ["None."], 1):
        lines = _wrap(w[:1].upper() + w[1:] + ("" if w.endswith(".") else "."), "F1", 8.5, W - 18)
        doc.need(11 * len(lines) + 2)
        doc.y -= 11
        doc.text(x0, doc.y, f"{i}.", "F1", 8.5)
        for j, ln in enumerate(lines):
            if j:
                doc.y -= 11
            doc.text(x0 + 18, doc.y, ln, "F1", 8.5)
        doc.y -= 2

    # 6 Records.
    doc.heading("6  Records and reproducibility")
    for inp in c["inputs"]:
        doc.need(36)
        doc.y -= 12
        doc.text(x0, doc.y, inp["file"], "F2", 8.5)
        doc.text_right(xr, doc.y, f"pixel size {_sig(inp.get('pixel_size_nm'), 4)} nm; {inp.get('width_px')} x "
                                  f"{inp.get('height_px_analyzed')} px analysed; {inp.get('fibre_pieces', '') if fib else inp.get('particles_included', '')} {'fibre pieces' if fib else 'particles'}",
                       "F1", 8, MUTE)
        doc.para("Scale: " + str(inp.get("scale_source", "")), x0, W, "F1", 8, MUTE, 1.25)
        doc.para("SHA-256  " + inp.get("sha256", ""), x0, W, "F3", 7.5, MUTE, 1.25)
    doc.y -= 6
    doc.para("Parameters: " + "; ".join(f"{k} = {json.dumps(v)}" for k, v in c.get("parameters", {}).items()) + ".",
             x0, W, "F1", 7.5, MUTE, 1.3)
    doc.y -= 6
    doc.para("Result hash (SHA-256 over input files, parameters and results):", x0, W, "F1", 8.5)
    doc.para(c.get("result_hash", ""), x0, W, "F3", 8)
    doc.para(f"Running PartiCert {ver} on the same files with the same parameters reproduces this hash. The complete record "
             f"is certificate.json; every detected object is listed in {'fibres.csv' if fib else 'particles.csv'}.", x0, W, "F1", 8, MUTE)
    doc.y -= 10
    doc.para("This report was produced automatically by software. It is not a calibration certificate issued by an "
             "accredited laboratory.", x0, W, "F1", 7.5, MUTE)

    pdf_path = os.fspath(pdf_path) if pdf_path else os.path.join(out_dir, "certificate.pdf")
    with open(pdf_path, "wb") as f:
        f.write(doc.build())
    return pdf_path
