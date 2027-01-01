"""Spanish text for the notes and errors of the manual tools.

The certificate and the report keep the English text; the measuring page of the
app, which is in Spanish, shows these. ``{}`` stands for a number or a name; what
it holds is translated too when it has an entry. test_manual_es.py fails when a
note is added to a tool without its Spanish text.
"""

from __future__ import annotations

import re

_TEXTS = {
    # Lines
    "{} of {} lines had no clear edge at both ends and are not in the mean":
        "{} de {} líneas no tienen un borde claro en los dos extremos y no entran en la media",
    "{} of {} lines end on the information strip, which cuts the object off, and are not in the mean":
        "{} de {} líneas terminan en la franja de información, que corta el objeto, y no entran en la media",
    "{} of {} lines: the edges found did not match the ends drawn (inner detail or a neighbour) and are not in the "
    "mean; draw from edge to edge, or untick edge snapping to keep your ends":
        "{} de {} líneas: los bordes encontrados no coinciden con los extremos que trazaste (detalle interno o una "
        "partícula vecina) y no entran en la media; traza de borde a borde, o quita «Ajustar los extremos al borde» "
        "para conservar los tuyos",
    "edges not snapped: the result depends on where each end was clicked":
        "extremos sin ajustar: el resultado depende de dónde hiciste clic",
    "soft edges: the width depends a lot on where on the edge it is taken. On dome-shaped objects (such as bacteria "
    "in AFM) lines at half height came out about 14 % shorter than the outline a person draws; if you mean the base "
    "or outer rim, choose the outer edge (edge level 0.2) and check the drawn ends":
        "bordes suaves: el ancho cambia mucho según en qué parte del borde se tome. En objetos con forma de domo (como "
        "bacterias en AFM) las líneas a media altura salieron cerca de 14 % más cortas que el contorno que traza una "
        "persona; si buscas la base o el borde de afuera, elige «Borde exterior» y revisa los extremos dibujados",
    "a snapped line without a note can still be wrong: on annotated public images 1 in 12 to 1 in 3 were more than "
    "10 % off, and on TEM images they came out 6 to 9 % short; check the drawn ends":
        "una línea sin aviso también puede estar mal: en imágenes públicas anotadas, de 1 de cada 12 a 1 de cada 3 "
        "fallaron por más de 10 %, y en TEM salieron de 6 a 9 % cortas; revisa los extremos dibujados",
    "no lines to measure": "no hay líneas que medir",
    "draw at least one line": "traza al menos una línea",
    "no line has a clear edge at both ends that matches the line drawn; draw from edge to edge or measure with "
    "snap=False":
        "No encontré bordes que coincidan con tus líneas. Trázalas de borde a borde, o quita «Ajustar los extremos al "
        "borde» para usar tus puntos.",
    # Any certificate
    "the typical {} is only {} px: use higher magnification":
        "{} típico es de solo {} px: usa más aumento",
    "width": "el ancho", "distance": "la distancia", "equivalent diameter": "el diámetro equivalente",
    "pixel size taken from the file metadata": "la escala se tomó de los datos del archivo",
    "pixel size unknown: give pixel_size_nm or use a file that stores it": "falta la escala: ponla en el paso 1",
    "pixel size unknown: set the scale first": "falta la escala: ponla en el paso 1",
    # Areas
    "point ({}, {}): {}; left out": "punto ({}, {}): {}; no se midió",
    "outside the image": "está fuera de la imagen",
    "point outside the image": "está fuera de la imagen",
    "no object with a clear edge at this point": "no hay un objeto con borde claro ahí",
    "the point is on the background": "está sobre el fondo",
    "no rounded object found at this point": "no hay un objeto redondeado ahí",
    "no closed edge around this point": "no hay un borde cerrado alrededor",
    "the object is cut by the image border": "la imagen corta el objeto",
    "the object is cut off by the information strip": "la franja de información corta el objeto",
    "the point is on the information strip": "el punto está sobre la franja de información",
    "the point is on something drawn on the image (scale bar, letters or a label), not on a particle; if it is one, "
    "outline it with points":
        "está sobre algo escrito en la imagen (barra de escala, letras o una etiqueta), no sobre una partícula; si lo "
        "es, delinéala con «Puntos»",
    "object {}: it looks like a letter or a bar drawn on the image; check that it is a particle":
        "objeto {}: parece una letra o una barra dibujada en la imagen; revisa que sea una partícula",
    "no particle found at this point": "no hay una partícula ahí",
    "the outline runs to the image border (object cut off, or no closed edge at this point)":
        "el contorno llega a la orilla de la imagen (objeto cortado, o sin borde cerrado ahí)",
    "the outline found does not contain the click": "el contorno encontrado no contiene tu clic",
    "point ({}, {}): what was outlined barely differs from its surroundings (noise or background); left out. If it is "
    "a particle, outline it with points":
        "punto ({}, {}): lo delineado casi no se distingue de su alrededor (ruido o fondo); no se midió. Si es una "
        "partícula, delinéala con «Puntos»",
    "point ({}, {}): what was outlined is the support or a patch of it, lighter or darker the opposite way to the "
    "particles of this image; left out. If you want to measure it, outline it with points":
        "punto ({}, {}): lo delineado es el soporte o una mancha de él, de tono contrario al de las partículas de esta "
        "imagen; no se midió. Si quieres medirlo, delinéalo con «Puntos»",
    "point ({}, {}): this looks like background (a gap or a faint patch), not like the other particles; left out. "
    "Outline it with points if it is one":
        "punto ({}, {}): parece fondo (un hueco o una mancha tenue), no una partícula como las otras; no se midió. Si "
        "lo es, delinéala con «Puntos»",
    "object {}: it may be the gap between other particles, not a particle (as dark or as light as the background, "
    "with particles around it); check it":
        "objeto {}: puede ser el hueco entre otras partículas y no una partícula (es tan oscuro o tan claro como el "
        "fondo y tiene partículas alrededor); revísalo",
    "object {}: Cellpose joined it to another clicked particle; they were divided between the clicks; check the line "
    "between them, or click once if it is one particle":
        "objeto {}: Cellpose lo unió con otra partícula en la que hiciste clic; se repartieron entre los clics; revisa "
        "la línea que las separa, o haz un solo clic si es una sola partícula",
    "object {}: the click is at the edge of this outline; if you meant a smaller particle beside or behind it, "
    "outline that one with points; if not, click nearer the centre":
        "objeto {}: el clic quedó en el borde de este contorno; si querías una partícula más pequeña, al lado o detrás, "
        "delinéala con «Puntos»; si no, haz clic más cerca del centro",
    "point ({}, {}): only a part of a uniform region was taken; if it is one irregular particle (star, dendrite, "
    "amorphous), untick the Cellpose separation":
        "punto ({}, {}): solo se tomó una parte de una zona uniforme; si es una sola partícula irregular (estrella, "
        "dendrita, amorfa), desmarca «Separar partículas juntas»",
    "point ({}, {}): same object as number {}; counted once":
        "punto ({}, {}): es el mismo objeto que el número {}; se cuenta una vez",
    "object {}: outlined as a rounded object, but it does not look round (corners may have been cut); check it on the "
    "image or outline it yourself with points (polygon)":
        "objeto {}: se contorneó como objeto redondeado, pero no parece redondo (pueden faltarle las esquinas); "
        "revísalo en la imagen o trázalo tú con puntos (polígono)",
    "object {}: there is a fainter layer around the outline (shell, coating or halo). If it is part of the particle, "
    "outline the whole with the oval or with points (polygon)":
        "objeto {}: hay una capa más tenue alrededor del contorno (corteza, recubrimiento o halo). Si es parte de la "
        "partícula, traza el conjunto con el óvalo o con puntos (polígono)",
    "object {}: irregular outline for a round object; check it on the image":
        "objeto {}: contorno irregular para un objeto redondo; revísalo en la imagen",
    "object {}: the outline has deep notches, so it is probably several touching particles; click each one, or outline "
    "it yourself with points (polygon). Fine if it is one irregular particle":
        "objeto {}: el contorno tiene entrantes profundas, así que quizá son varias partículas juntas; haz clic en cada "
        "una o delinéala con «Puntos → Área». Está bien si es una sola partícula irregular",
    "object {}: cut from a group of touching particles; check that the outline follows the one you clicked":
        "objeto {}: se separó de un grupo de partículas que se tocan; revisa que el contorno siga la que elegiste",
    "object {}: blurred edge: its size depends a lot on where on the edge it is taken (here, at half height); if the "
    "halo around it is part of the particle, choose the outer edge (edge level 0.2)":
        "objeto {}: borde borroso: su tamaño depende mucho de dónde se tome el borde (aquí, a media altura); si el halo "
        "que lo rodea es parte de la partícula, elige el borde exterior (nivel de borde 0.2)",
    "object {}: may be background noise (noisy image); check that it is a particle":
        "objeto {}: puede ser ruido del fondo (imagen con mucho ruido); revisa que sea una partícula",
    "object {}: found on a second attempt and its edge is blurred; check that the outline follows it":
        "objeto {}: se encontró en un segundo intento y su borde es borroso; revisa que el contorno lo siga",
    "object {}: faint against its surroundings; check that it is a particle and not noise":
        "objeto {}: casi no resalta de su alrededor; revisa que sea una partícula y no ruido",
    "touching objects were separated at the line between them; check their outlines":
        "los objetos que se tocan se separaron por la línea entre ellos; revisa sus contornos",
    "{} of {} objects were outlined as rounded shapes (grainy image or textured background)":
        "{} de {} objetos se delinearon como formas redondeadas (imagen granulada o fondo con textura)",
    "objects of different shapes are in the same mean; measure each kind on its own":
        "hay objetos de formas distintas en la misma media; mide cada tipo por separado",
    "an outline without a mark can still be wrong: on annotated public images about 1 in 7 was (1 in 4 to 1 in 5 on "
    "SEM, bacteria and cell images); check every outline on the image":
        "un contorno sin marca también puede estar mal: en imágenes públicas anotadas lo estuvo cerca de 1 de cada 7 (de "
        "1 de cada 4 a 1 de cada 5 en SEM, bacterias y células); revisa todos los contornos en la imagen",
    "no points to measure": "no hay puntos que medir",
    "click inside at least one object": "haz clic dentro de al menos un objeto",
    "no object found under the points; click inside objects with a clear edge":
        "no hay objetos bajo tus clics; haz clic dentro de objetos con borde claro",
    # Cellpose
    "{} of {} objects were outlined with Cellpose, {} with the classic method":
        "{} de {} objetos se delinearon con Cellpose y {} con el método clásico",
    "the two methods differ by {} % in the typical object (usual in clusters): check the outlines":
        "los dos métodos difieren {} % en el objeto típico (común en aglomerados): revisa los contornos",
    "Cellpose did not recognise most of the clicked objects: on such images (noisy HRTEM) the sizes are unreliable and "
    "the stated uncertainty is too small; outline them with points (polygon)":
        "Cellpose no reconoció la mayoría de los objetos: en imágenes así (HRTEM con ruido) los tamaños no son "
        "confiables y la incertidumbre declarada es demasiado pequeña; delinéalos con «Puntos → Área»",
    # Grains
    "object {}: the methods disagree on this grain; check its outline":
        "objeto {}: los métodos no coinciden en este grano; revisa su contorno",
    "grain mode: boundaries are estimated and about 1 grain in 4 was wrong in validation; look at every outline and "
    "redo the bad ones with points (polygon). Not for particles on a background":
        "modo granos: los bordes son estimados y en la validación cerca de 1 grano de cada 4 salió mal; revisa todos los "
        "contornos y rehaz los malos con «Puntos → Área». No sirve para partículas sobre un fondo",
    "no whole grain under the points (grains cut by the image edge are not measured)":
        "no hay un grano completo bajo tus clics (los que corta la orilla de la imagen no se miden)",
    # Threshold
    "the mean size changes a lot with the threshold level: check the outlines":
        "el tamaño medio cambia mucho con el nivel del umbral: revisa los contornos",
    "most of what this level takes looks like noise or texture, not particles: move the level, raise the smallest area "
    "or measure by clicks":
        "casi todo lo que toma este nivel parece ruido o textura, no partículas: mueve el nivel, sube el área mínima o "
        "mide con clics",
    "the objects cover {} % of the image: check bright/dark":
        "los objetos cubren {} % de la imagen: revisa si son claros u oscuros",
    "the image has a single grey value: nothing to threshold": "la imagen tiene un solo tono de gris: no hay qué separar",
    "{} scale bars, letters or labels drawn on the image were left out":
        "no se contaron {} barras de escala, letras o etiquetas dibujadas en la imagen",
    "{} objects look like a letter or a bar drawn on the image; check that they are particles":
        "{} objetos parecen una letra o una barra dibujada en la imagen; revisa que sean partículas",
    "only letters or a scale bar at this threshold: move the level":
        "con este umbral solo quedan letras o una barra de escala: mueve el nivel",
    "no object at this threshold: move the level or lower the smallest area":
        "no hay objetos con este umbral: mueve el nivel o baja el área mínima",
    "{} objects: raise the smallest area (or check bright/dark)":
        "{} objetos: sube el área mínima (o revisa si son claros u oscuros)",
    # Points
    "the points are on a straight line: no circle passes through them":
        "los puntos están en línea recta: ningún círculo pasa por ellos",
    "unknown kind of measurement": "tipo de medida desconocido",
    "{} needs {} points": "faltan o sobran puntos para esta medida ({}): van {}",
    "{} or more": "{} o más",
    "the three points of an angle must be different": "los tres puntos del ángulo deben ser distintos",
    "the oval has no width or no height": "el óvalo no tiene ancho o no tiene alto",
    "the two ends of the axis must be different": "los dos extremos del eje deben ser distintos",
    "put the third point on the side of the ellipse, away from the axis ends":
        "pon el tercer punto a un lado de la elipse, lejos de los extremos del eje",
    # Scale bar and files
    "trace along the scale bar from one end to the other": "traza sobre la barra de escala, de un extremo al otro",
    "trace along the scale bar": "traza sobre la barra de escala",
    "no scale bar found along that line": "no encontré una barra de escala en esa línea",
    "unknown image": "la imagen ya no está cargada; vuelve a abrirla",
    "{} is already loaded": "{} ya está cargada",
    "{}: not an image PartiCert reads (TIFF, DM3, DM4, PNG, JPEG, BMP, GIF, WebP, AFM .gwy/.ibw/.spm)":
        "{}: PartiCert no lee este tipo de archivo (sí lee TIFF, DM3, DM4, PNG, JPEG, BMP, GIF, WebP y AFM "
        ".gwy/.ibw/.spm)",
    "file too large": "el archivo es demasiado grande",
}

# Entries without a gap first, then the longest: the most specific one wins.
_RULES = [(re.compile("(.+?)".join(map(re.escape, en.split("{}"))), re.S), es)
          for en, es in sorted(_TEXTS.items(), key=lambda t: ("{}" in t[0], -len(t[0])))]


def spanish(text: str) -> str | None:
    """The Spanish text of a note or error, or None when there is none."""
    for rule, es in _RULES:
        m = rule.fullmatch(text)
        if m:
            return es.format(*(spanish(g) or g for g in m.groups()))
    return None
