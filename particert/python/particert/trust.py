"""\"Can I trust this result?\" — a plain-language traffic light built from the
certificate (and the particle table), for people who are not metrologists.

Eight questions, each answered ``ok`` (green), ``caution`` (amber) or
``problem`` (red), with what was found and what to do; the overall level is
the worst of them. Texts in English and Spanish. Nothing here changes the
result: it only reads checks that the analysis already made.

>>> t = trust(certificate, rows)
>>> t["overall"], [i["level"] for i in t["items"]]
"""

from __future__ import annotations

import re
from collections import Counter

LEVELS = ("ok", "caution", "problem")
SMALL_PX = 15.0   # below: edge effects of a few percent (Cellpose validation, synthetic tests)
TINY_PX = 7.0     # below: digitisation and blur dominate
MIXED_SHAPE_SHARE = 0.7
SHAPE_ES = {"round": "redondas", "square": "cuadradas", "triangle": "triangulares",
            "hexagon": "hexagonales", "rod": "alargadas (rods)", "irregular": "irregulares",
            "unresolved": "demasiado pequeñas para distinguir la forma"}
SHAPE_EN = {"square": "square / cube", "rod": "rod / wire"}
SOURCE_ES = {"sampling": "muestreo", "calibration": "calibración", "segmentation": "segmentación",
             "diameter_definition": "definición del diámetro", "edge_criterion": "criterio de borde",
             "selection_bias": "sesgo de selección", "particle_splitting": "separación de partículas",
             "touching_particles": "partículas en contacto", "blur_correction": "corrección por desenfoque",
             "border_exclusion": "exclusión en el borde", "support_threshold": "umbral de la película soporte",
             "small_faint_objects": "objetos pequeños y tenues", "edge_definition": "definición del borde"}


def _worst(levels):
    return max(levels, key=LEVELS.index) if levels else "ok"


def _item(iid, level, q, a, todo=None):
    return {"id": iid, "level": level, "q": q, "a": a, "todo": todo}


def _reason(statement: str) -> str:
    m = re.match(r"^NOT CERTIFIED \(([^)]+)\)", statement or "")
    return m.group(1) if m else ""


def _detection(c):
    ua = c.get("unresolved_aggregates") or {}
    ex = c.get("excluded") or {}
    n = (c.get("result") or {}).get("n_particles") or 0
    frac = float(ua.get("area_fraction") or 0.0)
    agg = int(ex.get("aggregates", 0)) + int(ex.get("fragments", 0))
    noise = int(ex.get("undetectable", 0)) + int(ex.get("background_texture", 0))
    leaked = sum(int(i.get("unclosed_contours", 0)) for i in c.get("inputs") or [])
    excl = agg / max(n + agg, 1)
    q = {"en": "Did it find the particles?", "es": "¿Encontró bien las partículas?"}
    if ua.get("fibre_like"):
        return _item("detection", "problem", q,
                     {"en": f"{100 * frac:.0f} % of what looks like particles lies in clumps that could not be split, and much of it looks like fibres or wires.",
                      "es": f"El {100 * frac:.0f} % de lo que parecen partículas está en grumos que no se pudieron separar, y buena parte parecen fibras o hilos."},
                     {"en": "If the sample is a mat of fibres or wires, measure the fibre diameter: choose the kind of images 'Fibres' (command line: --fibres). If it is particles, use images with less agglomeration or Cellpose.",
                      "es": "Si la muestra es una malla de fibras o hilos, mide el diámetro de las fibras: elige el tipo de imagen 'Fibras' (línea de comandos: --fibres). Si son partículas, usa imágenes con menos aglomeración o Cellpose."})
    if ua.get("exceeded"):
        return _item("detection", "problem", q,
                     {"en": f"{100 * frac:.0f} % of what looks like particles lies in clumps that could not be split, so most of the material was not measured.",
                      "es": f"El {100 * frac:.0f} % de lo que parecen partículas está en grumos que no se pudieron separar: la mayor parte del material no se midió."},
                     {"en": "Use images with less agglomeration, the support-film option, or Cellpose (densely agglomerated particles).",
                      "es": "Usa imágenes con menos aglomeración, la opción de película soporte o Cellpose (partículas muy aglomeradas)."})
    if frac > 0.2 or excl > 0.3:
        return _item("detection", "caution", q,
                     {"en": f"Most particles were found, but {100 * frac:.0f} % of the foreground area is in clumps that could not be split and {agg} touching objects were left out ({100 * excl:.0f} %). The result describes the separable particles.",
                      "es": f"Encontró la mayoría, pero el {100 * frac:.0f} % del área está en grumos que no se pudieron separar y se dejaron fuera {agg} objetos que se tocan ({100 * excl:.0f} %). El resultado describe las partículas separables."},
                     {"en": "Check the outlines in the report; if clumps are common, try Cellpose or less concentrated samples.",
                      "es": "Revisa los contornos en el informe; si hay muchos grumos, prueba Cellpose o muestras menos concentradas."})
    extra = []
    if noise:
        extra.append({"en": f"{noise} faint objects were set aside as noise or texture",
                      "es": f"{noise} objetos tenues se descartaron como ruido o textura"})
    if leaked:
        extra.append({"en": f"{leaked} outlines could not be closed", "es": f"{leaked} contornos no se pudieron cerrar"})
    tail = {k: ("; " + "; ".join(e[k] for e in extra) + ".") if extra else "." for k in ("en", "es")}
    return _item("detection", "ok", q,
                 {"en": f"Yes: {n} particles measured, {agg} touching objects left out" + tail["en"],
                  "es": f"Sí: {n} partículas medidas, {agg} objetos que se tocan quedaron fuera" + tail["es"]})


def _scale(c, warnings):
    srcs = [i.get("scale_source", "") for i in c.get("inputs") or []]
    q = {"en": "Is the scale right?", "es": "¿La escala es correcta?"}
    differ = any("differs from metadata" in w for w in warnings)
    if differ:
        return _item("scale", "caution", q,
                     {"en": "The pixel size you entered does not match the one stored in the file; the calibration uncertainty was enlarged.",
                      "es": "El tamaño de píxel que escribiste no coincide con el guardado en el archivo; se amplió la incertidumbre de calibración."},
                     {"en": "Check which value is right (scale bar, microscope record).",
                      "es": "Comprueba cuál es el correcto (barra de escala, registro del microscopio)."})
    if any("no metadata found" in s for s in srcs):
        return _item("scale", "caution", q,
                     {"en": "The pixel size was typed in and the file has none to compare with.",
                      "es": "El tamaño de píxel se escribió a mano y el archivo no trae uno para comparar."},
                     {"en": "Measure the scale bar in the app (Measure scale bar) or use the original microscope file.",
                      "es": "Mide la barra de escala en la app (Medir la barra de escala) o usa el archivo original del microscopio."})
    if any("regions file" in s for s in srcs):
        return _item("scale", "ok", q, {"en": "Yes: measured on the image's scale bar.",
                                         "es": "Sí: medida sobre la barra de escala de la imagen."})
    return _item("scale", "ok", q, {"en": "Yes: read from the microscope file.",
                                     "es": "Sí: leída del archivo del microscopio."})


def _resolution(c, rows):
    px = {i.get("file"): float(i.get("pixel_size_nm") or 0) for i in c.get("inputs") or []}
    sizes = sorted(float(r["ecd_nm"]) / px[r["image"]] for r in rows
                   if r.get("included") == "true" and px.get(r.get("image")))
    q = {"en": "Are the particles large enough in the image?",
         "es": "¿Las partículas se ven con suficiente detalle?"}
    if not sizes:
        return None
    med = sizes[len(sizes) // 2]
    if med < TINY_PX:
        return _item("resolution", "problem", q,
                     {"en": f"The typical particle is only {med:.0f} pixels across; the pixel grid and blur dominate its outline.",
                      "es": f"La partícula típica mide solo {med:.0f} píxeles; la cuadrícula de píxeles y el desenfoque dominan su contorno."},
                     {"en": "Image at higher magnification (at least 15 pixels per particle).",
                      "es": "Toma las imágenes con más aumento (al menos 15 píxeles por partícula)."})
    if med < SMALL_PX:
        return _item("resolution", "caution", q,
                     {"en": f"The typical particle is {med:.0f} pixels across: usable, but the edge position weighs a few percent.",
                      "es": f"La partícula típica mide {med:.0f} píxeles: sirve, pero la posición del borde pesa unos pocos por ciento."},
                     {"en": "Higher magnification would reduce the uncertainty.",
                      "es": "Con más aumento bajaría la incertidumbre."})
    return _item("resolution", "ok", q,
                 {"en": f"Yes: the typical particle is {med:.0f} pixels across.",
                  "es": f"Sí: la partícula típica mide {med:.0f} píxeles."})


def _selection(c, warnings):
    s = c.get("selection_test")
    q = {"en": "Were small and large particles found equally well?",
         "es": "¿Detectó por igual las partículas pequeñas y las grandes?"}
    if not s:
        external = (c.get("parameters") or {}).get("external_masks")
        return _item("selection", "caution", q,
                     {"en": "Not tested" + (" (outlines from another tool)." if external else "."),
                      "es": "No se comprobó" + (" (contornos de otra herramienta)." if external else ".")},
                     None if external else {"en": "Leave the spike-in test on (Advanced settings).",
                                            "es": "Deja activada la prueba de inserción (Ajustes avanzados)."})
    r, (lo, hi) = s["capture_ratio_d90_d10"], s["capture_ratio_ci95"]
    if s.get("size_selective"):
        return _item("selection", "problem", q,
                     {"en": f"No: copies of large particles pasted into the image were found {r:.1f} times as often as copies of small ones, so the mean is biased.",
                      "es": f"No: copias de partículas grandes pegadas en la imagen se encontraron {r:.1f} veces más que las de pequeñas, así que la media está sesgada."},
                     {"en": "Trace the particles with another tool (Cellpose, manual) and load them as masks.",
                      "es": "Traza las partículas con otra herramienta (Cellpose, a mano) y cárgalas como máscaras."})
    if lo > 1.0 or hi < 1.0 or r > 1.5 or r < 1 / 1.5:
        return _item("selection", "caution", q,
                     {"en": f"Almost: the capture ratio is {r:.2f} (95 % interval {lo:.2f} to {hi:.2f}); its effect is included in the uncertainty.",
                      "es": f"Casi: la razón de captura es {r:.2f} (intervalo 95 % de {lo:.2f} a {hi:.2f}); su efecto está incluido en la incertidumbre."})
    return _item("selection", "ok", q,
                 {"en": f"Yes: copies of small and large particles pasted into the image were found equally often (ratio {r:.2f}).",
                  "es": f"Sí: copias de partículas pequeñas y grandes pegadas en la imagen se encontraron igual de seguido (razón {r:.2f})."})


def _zone(c):
    z = c.get("zone_check")
    q = {"en": "Is the measured area representative?", "es": "¿La zona medida es representativa?"}
    if not z:
        return _item("zone", "ok", q, {"en": "The whole image was measured.",
                                        "es": "Se midió la imagen completa."})
    v = z["verdict"]
    if v == "not_checked":
        return _item("zone", "caution", q,
                     {"en": f"Only part of the image was measured and there are too few particles outside it ({z['n_outside']}) to compare.",
                      "es": f"Se midió solo una parte de la imagen y hay muy pocas partículas fuera ({z['n_outside']}) para comparar."},
                     {"en": "State why that area was chosen, or measure more images.",
                      "es": "Indica por qué se eligió esa zona, o mide más imágenes."})
    o, i = z["mean_outside_nm"], z["mean_inside_nm"]
    if v == "consistent":
        return _item("zone", "ok", q,
                     {"en": f"Yes: outside the drawn area the particles have the same mean size ({o:.1f} vs {i:.1f} nm).",
                      "es": f"Sí: fuera de la zona dibujada las partículas tienen el mismo tamaño medio ({o:.1f} frente a {i:.1f} nm)."})
    if v == "differs_slightly":
        return _item("zone", "caution", q,
                     {"en": f"Mostly: outside the drawn area the mean is {o:.1f} nm vs {i:.1f} nm inside, a difference within the uncertainty.",
                      "es": f"En general sí: fuera de la zona la media es {o:.1f} nm frente a {i:.1f} nm dentro, una diferencia dentro de la incertidumbre."})
    return _item("zone", "problem", q,
                 {"en": f"No: outside the drawn area the mean is {o:.1f} nm, inside {i:.1f} nm. The result describes only that area.",
                  "es": f"No: fuera de la zona dibujada la media es {o:.1f} nm y dentro {i:.1f} nm. El resultado describe solo esa zona."},
                 {"en": "Enlarge the area, measure the whole image, or add images.",
                  "es": "Amplía la zona, mide la imagen completa o añade imágenes."})


def _sampling(c):
    R = c.get("result") or {}
    n, ni = R.get("n_particles") or 0, R.get("n_images") or 0
    need = (c.get("recommendation") or {}).get("particles_needed")
    q = {"en": "Were enough particles and images measured?",
         "es": "¿Se midieron suficientes partículas e imágenes?"}
    if n < 30:
        return _item("sampling", "problem", q,
                     {"en": f"No: only {n} particles (at least 30 are needed for a result).",
                      "es": f"No: solo {n} partículas (se necesitan al menos 30 para dar un resultado)."},
                     {"en": "Add images.", "es": "Añade imágenes."})
    if ni < 3:
        return _item("sampling", "caution", q,
                     {"en": f"{n} particles, but in {ni} image(s): differences between areas of the sample are not included in the uncertainty.",
                      "es": f"{n} partículas, pero en {ni} imagen(es): las diferencias entre zonas de la muestra no entran en la incertidumbre."},
                     {"en": "Measure at least 3 images from different areas.",
                      "es": "Mide al menos 3 imágenes de zonas distintas."})
    more = (f" For a 1 % sampling uncertainty about {need} would be needed." if need and need > n else "")
    mas = (f" Para una incertidumbre de muestreo del 1 % harían falta unas {need}." if need and need > n else "")
    return _item("sampling", "ok", q, {"en": f"Yes: {n} particles in {ni} images." + more,
                                        "es": f"Sí: {n} partículas en {ni} imágenes." + mas})


def _population(c, rows, shape_summary):
    reason = _reason((c.get("result") or {}).get("statement", ""))
    q = {"en": "Is it one kind of particle?", "es": "¿Es un solo tipo de partícula?"}
    if reason == "two size populations":
        return _item("population", "problem", q,
                     {"en": "No: the objects fall into two size groups (for example particles and dust), so one mean describes neither.",
                      "es": "No: los objetos forman dos grupos de tamaño (por ejemplo partículas y polvo), así que una sola media no describe a ninguno."},
                     {"en": "Raise the minimum area or draw a zone so that only the particles of interest are measured.",
                      "es": "Sube el área mínima o dibuja una zona para medir solo las partículas de interés."})
    if reason == "composite figure":
        return _item("population", "problem", q,
                     {"en": "The image is a figure with several panels, which may have different scales.",
                      "es": "La imagen es una figura con varios paneles, que pueden tener escalas distintas."},
                     {"en": "Split the panels (Split panels) and measure each micrograph.",
                      "es": "Separa los paneles (Separar paneles) y mide cada micrografía."})
    counts = {k: v for k, v in ((shape_summary or {}).get("counts") or {}).items() if k != "unresolved"}
    tot = sum(counts.values())
    if tot >= 10:
        dom, nd = Counter(counts).most_common(1)[0]
        if nd / tot < MIXED_SHAPE_SHARE:
            top = Counter(counts).most_common(3)
            mix = ", ".join(f"{SHAPE_EN.get(k, k)} {100 * v / tot:.0f} %" for k, v in top)
            mez = ", ".join(f"{SHAPE_ES.get(k, k)} {100 * v / tot:.0f} %" for k, v in top)
            return _item("population", "caution", q,
                         {"en": f"Mixed shapes ({mix}): the mean diameter mixes them; the shape table gives each class on its own.",
                          "es": f"Formas mezcladas ({mez}): el diámetro medio las mezcla; la tabla de formas da cada clase por separado."},
                         {"en": "Report the per-shape sizes, or check whether some objects are debris.",
                          "es": "Reporta los tamaños por forma, o revisa si algunos objetos son residuos."})
    dom = Counter(counts).most_common(1)[0][0] if tot else None
    return _item("population", "ok", q,
                 {"en": "Yes: one size group" + (f", mostly {SHAPE_EN.get(dom, dom)} particles." if dom else "."),
                  "es": "Sí: un solo grupo de tamaños" + (f", sobre todo partículas {SHAPE_ES.get(dom, dom)}." if dom else ".")})


def _statement(c):
    R = c.get("result") or {}
    mc = c.get("monte_carlo_check") or {}
    q = {"en": "Is the uncertainty statement sound?", "es": "¿La incertidumbre declarada es sólida?"}
    if not R.get("certified"):
        why = _reason(R.get("statement", "")) or "see the warnings"
        return _item("statement", "problem", q,
                     {"en": f"No uncertainty is stated ({why}); the value describes only the measured objects.",
                      "es": f"No se declara incertidumbre ({why}); el valor describe solo los objetos medidos."},
                     {"en": "Fix the red items above and measure again.",
                      "es": "Corrige los puntos en rojo de arriba y vuelve a medir."})
    if mc.get("expanded_uncertainty_enlarged"):
        return _item("statement", "caution", q,
                     {"en": "Yes, but the simple calculation was too optimistic; the uncertainty was enlarged to the Monte Carlo interval.",
                      "es": "Sí, pero el cálculo simple era demasiado optimista; la incertidumbre se amplió al intervalo de Monte Carlo."})
    top = c.get("dominant_source") or ""
    return _item("statement", "ok", q,
                 {"en": f"Yes: every source was evaluated and checked by Monte Carlo (largest: {top.replace('_', ' ')}).",
                  "es": f"Sí: se evaluaron todas las fuentes y se comprobaron por Monte Carlo (la mayor: {SOURCE_ES.get(top, top.replace('_', ' '))})."})


HEAD = {
    "ok": {"en": "Reliable: all checks passed.", "es": "Confiable: pasó todas las comprobaciones."},
    "caution": {"en": "Usable with care: read the amber points.",
                "es": "Utilizable con cuidado: revisa los puntos en ámbar."},
    "problem": {"en": "Not reliable as it stands: fix the red points.",
                "es": "No confiable tal como está: corrige los puntos en rojo."},
}


def _fibre_items(c):
    """Traffic light items for a fibre-mode certificate."""
    R = c.get("result") or {}
    w = c.get("warnings") or []
    ex = c.get("excluded") or {}
    n, ni = R.get("n_fibres") or 0, R.get("n_images") or 0
    med = R.get("median_width_px")
    pieces = sum(i.get("fibre_pieces", 0) for i in c.get("inputs") or [])
    notm = ex.get("too_few_profiles", 0)
    thin = ex.get("thinner_than_blur", 0)
    items = []
    q = {"en": "Were the fibres found properly?", "es": "¿Encontró bien las fibras?"}
    if n == 0:
        items.append(_item("detection", "problem", q,
                           {"en": "No fibre piece could be measured.", "es": "No se pudo medir ningún tramo de fibra."},
                           {"en": "Check that the image shows fibres with a clear background between them; use higher magnification.",
                            "es": "Comprueba que la imagen muestre fibras con fondo visible entre ellas; usa más aumento."}))
    elif R.get("fibre_cover") is not None and R["fibre_cover"] < 0.03:
        items.append(_item("detection", "problem", q,
                           {"en": f"Hardly: the {n} fibre pieces measured cover only {100 * R['fibre_cover']:.1f} % of the fibre-coloured area, so most of the image is not separate fibres (bundles, films, particles or background texture).",
                            "es": f"Apenas: los {n} tramos medidos cubren solo el {100 * R['fibre_cover']:.1f} % del área del color de las fibras; casi toda la imagen no son fibras separadas (haces, películas, partículas o textura del fondo)."},
                           {"en": "Check the overlay: if the fibres lie in bundles or the image shows particles, fibre mode does not apply; use images where single fibres are visible.",
                            "es": "Revisa la superposición: si las fibras están en haces o la imagen muestra partículas, el modo fibras no aplica; usa imágenes donde se vean fibras sueltas."}))
    elif pieces and notm > 0.5 * pieces:
        items.append(_item("detection", "caution", q,
                           {"en": f"Partly: {notm} of {pieces} fibre pieces had no clear edges (crossings, fibres on top of each other, out of focus) and were not measured.",
                            "es": f"En parte: {notm} de {pieces} tramos de fibra no tenían bordes claros (cruces, fibras encimadas, fuera de foco) y no se midieron."},
                           {"en": "Prefer areas where fibres lie apart, or images of a thinner mat.",
                            "es": "Prefiere zonas donde las fibras estén separadas, o imágenes de una malla más delgada."}))
    else:
        items.append(_item("detection", "ok", q,
                           {"en": f"Yes: {n} fibre pieces with clear edges on both sides.",
                            "es": f"Sí: {n} tramos de fibra con bordes claros a ambos lados."}))
    items.append(_scale(c, w))
    q = {"en": "Are the fibres wide enough in the image?", "es": "¿Las fibras se ven con suficiente ancho?"}
    if med is None or not med == med:
        pass
    elif med < 3:
        items.append(_item("resolution", "problem", q,
                           {"en": f"No: the typical fibre is {med:.1f} pixels wide; its edges are mostly pixel grid and blur.",
                            "es": f"No: la fibra típica mide {med:.1f} píxeles de ancho; sus bordes son sobre todo cuadrícula de píxeles y desenfoque."},
                           {"en": "Take the images at higher magnification (at least 6 pixels across a fibre).",
                            "es": "Toma las imágenes con más aumento (al menos 6 píxeles a lo ancho de una fibra)."}))
    elif med < 6 or thin:
        extra_en = f" {thin} fibre pieces were thinner than the blur and left out, so thin fibres are under-represented." if thin else ""
        extra_es = f" {thin} tramos eran más delgados que el desenfoque y quedaron fuera, así que las fibras delgadas están poco representadas." if thin else ""
        items.append(_item("resolution", "caution", q,
                           {"en": f"Barely: the typical fibre is {med:.1f} pixels wide." + extra_en,
                            "es": f"Apenas: la fibra típica mide {med:.1f} píxeles de ancho." + extra_es},
                           {"en": "Higher magnification would make the thin fibres measurable.",
                            "es": "Con más aumento las fibras delgadas se podrían medir."}))
    else:
        items.append(_item("resolution", "ok", q,
                           {"en": f"Yes: the typical fibre is {med:.0f} pixels wide.",
                            "es": f"Sí: la fibra típica mide {med:.0f} píxeles de ancho."}))
    if any("blur not estimated" in x for x in w):
        items.append(_item("blur", "caution",
                           {"en": "Was the blur accounted for?", "es": "¿Se tomó en cuenta el desenfoque?"},
                           {"en": "Not everywhere: too few wide fibres to estimate the blur; thin fibres may look thicker than they are.",
                            "es": "No en todas las imágenes: hay pocas fibras anchas para estimar el desenfoque; las fibras delgadas pueden verse más gruesas."}))
    if any((i.get("region") or {}).get("crop") and not (i.get("region") or {}).get("auto_margins")
           for i in c.get("inputs") or []):
        items.append(_item("zone", "caution", {"en": "Is the measured area representative?", "es": "¿La zona medida es representativa?"},
                           {"en": "Only the drawn area was measured; in fibre mode it is not compared with the rest of the image.",
                            "es": "Se midió solo la zona dibujada; en el modo fibras no se compara con el resto de la imagen."},
                           {"en": "State why that area was chosen, or measure the whole image.",
                            "es": "Indica por qué se eligió esa zona, o mide la imagen completa."}))
    else:
        items.append(_zone(c))
    q = {"en": "Were enough fibres and images measured?", "es": "¿Se midieron suficientes fibras e imágenes?"}
    if n < 30:
        items.append(_item("sampling", "problem", q,
                           {"en": f"No: only {n} fibre pieces (at least 30 are needed for a result).",
                            "es": f"No: solo {n} tramos de fibra (se necesitan al menos 30 para dar un resultado)."},
                           {"en": "Add images.", "es": "Añade imágenes."}))
    elif ni < 3:
        items.append(_item("sampling", "caution", q,
                           {"en": f"{n} fibre pieces, but in {ni} image(s): differences between areas of the mat are not included in the uncertainty.",
                            "es": f"{n} tramos de fibra, pero en {ni} imagen(es): las diferencias entre zonas de la malla no entran en la incertidumbre."},
                           {"en": "Measure at least 3 images from different areas.",
                            "es": "Mide al menos 3 imágenes de zonas distintas."}))
    else:
        items.append(_item("sampling", "ok", q, {"en": f"Yes: {n} fibre pieces in {ni} images.",
                                                  "es": f"Sí: {n} tramos de fibra en {ni} imágenes."}))
    q = {"en": "Is the uncertainty statement sound?", "es": "¿La incertidumbre declarada es sólida?"}
    if not R.get("certified"):
        why = _reason(R.get("statement", "")) or "see the warnings"
        items.append(_item("statement", "problem", q,
                           {"en": f"No uncertainty is stated ({why}); the value describes only the measured fibres.",
                            "es": f"No se declara incertidumbre ({why}); el valor describe solo las fibras medidas."},
                           {"en": "Fix the red items above and measure again.",
                            "es": "Corrige los puntos en rojo de arriba y vuelve a medir."}))
    else:
        top = c.get("dominant_source") or ""
        items.append(_item("statement", "ok", q,
                           {"en": f"Yes: sampling, scale, edge definition and blur were evaluated (largest: {top.replace('_', ' ')}).",
                            "es": f"Sí: se evaluaron muestreo, escala, definición del borde y desenfoque (la mayor: {SOURCE_ES.get(top, top.replace('_', ' '))})."}))
    return items


def trust(certificate: dict, rows=None, shape_summary: dict | None = None) -> dict:
    """Traffic light from a certificate. rows: particle table (dicts, as in
    particles.csv) for the particle size in pixels; shape_summary: the
    ``summary`` of ``shape.summarize`` for mixed shapes."""
    c = certificate
    if c.get("mode") == "fibres":
        items = _fibre_items(c)
        overall = _worst([i["level"] for i in items])
        return {"overall": overall, "headline": HEAD[overall], "items": items}
    w = c.get("warnings") or []
    items = [_detection(c), _scale(c, w), _resolution(c, rows or []), _selection(c, w),
             _zone(c), _sampling(c), _population(c, rows or [], shape_summary), _statement(c)]
    items = [i for i in items if i]
    # When detection failed, questions about the measured particles have no
    # meaningful answer: say so instead of a misleading green.
    if items[0]["level"] == "problem":
        for i in items:
            if i["id"] in ("selection", "population") and i["level"] == "ok":
                i["level"] = "caution"
                i["a"] = {"en": "Cannot be judged: the particles were not found properly (first point).",
                          "es": "No se puede evaluar: las partículas no se encontraron bien (primer punto)."}
                i["todo"] = None
    overall = _worst([i["level"] for i in items])
    return {"overall": overall, "headline": HEAD[overall], "items": items}
