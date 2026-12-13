# Gate 0 — Software libre para tamaño de partícula SEM/TEM con incertidumbre

Fecha: 2026-12-11 · Autor: Andrés Monreal Hernández · Estado: **GO con alcance acotado** · MVP v0.1.0 construido y validado en sintéticas (2026-12-12)
Nombre provisional: **PartiCert** (pendiente revisar que esté libre en PyPI, crates.io y GitHub)

## 1. Qué ya existe (no conviene duplicarlo)

| Herramienta | Qué hace | Qué le falta |
|---|---|---|
| ImageJ/Fiji (+ ParticleSizer) | Umbral + Analyze Particles | Escala manual, sin incertidumbre por medición |
| AutoEM | Adquisición y análisis TEM automático | Ligado a la adquisición, sin presupuesto de incertidumbre |
| NanoPSD (2026) | Detección y clasificación de forma SEM/TEM | Sin incertidumbre |
| LIST (LLNL) | GUI C++/Qt de tamaño/morfología SEM | Sin incertidumbre |
| NPSize | Ajuste lognormal + IC de la media geométrica | Sólo el término estadístico (muestreo) |
| NC-TEM Analyzer | Calibración automática + tamaño (TEM coloidal) | Sin presupuesto completo |
| Métodos DL / SAM / YOLO-OCR | Segmentación y lectura de barra de escala | Prototipos; no cuantifican cuánto cambia el resultado |

**Conclusión:** la segmentación automática y la lectura de escala **ya están resueltas** (campo saturado).
No hay que competir ahí.

## 2. El hueco real (novedad)

Ninguna herramienta encontrada entrega un **presupuesto de incertidumbre completo y automático** por análisis,
en el espíritu de GUM / ISO 21363, que separe las fuentes que la literatura ya identifica como dominantes:

1. **Calibración** (tamaño de píxel desde metadatos vs. barra de escala; discrepancia entre ambos).
2. **Criterio de borde / umbral**: barrido del umbral → cuánto se mueve el diámetro
   (NIST reporta ~3 nm de diferencia sólo por la regla de borde en SEM).
3. **Definición de diámetro** (Feret, área equivalente, elipse): cambia la distribución aun con el mismo contorno.
4. **Muestreo / número de partículas** (bootstrap; ISO sugiere ~500 pero no liga N a la incertidumbre).
5. **Partículas en el borde / aglomerados** (exclusión y su efecto).

Salida: un **"certificado de medición"** por análisis (JSON + PDF/HTML):
`d = 48.2 ± 3.1 nm (k=2)`, con la contribución de cada fuente, hash de las imágenes, versión y parámetros.
Así el usuario sabe **qué fuente domina** y **cuántas partículas más necesita medir**.

Pregunta del paper: *¿cuánta de la incertidumbre de un tamaño reportado por SEM/TEM es invisible en la práctica habitual?*
Esto encaja con la línea de auditoría/reproducibilidad (SimCert, IA-Nano) sin duplicarla.

## 3. MVP (sencillo, de verdad)

Entrada: carpeta de TIFF SEM/TEM. Salida: CSV de partículas + certificado de incertidumbre.

1. Leer TIFF con metadatos FEI/Thermo y Zeiss; si no hay, el usuario da nm/píxel (sin OCR en v1).
2. Segmentación clásica y transparente (Otsu/adaptativo + watershed), **sin deep learning en v1**.
3. Barrido de umbral, tres definiciones de diámetro y bootstrap → presupuesto de incertidumbre.
4. Certificado JSON + reporte HTML con hash y parámetros; re-ejecutable con un solo comando.
5. Recomendación de N: "para ±2 % en la media necesitas ~N partículas".

Fuera de v1: GUI, OCR de barra de escala, deep learning, formatos .dm3/.emd, morfología compleja.

## 4. Tecnología

- **Núcleo en Rust** (`image`, `tiff`, `ndarray`, `rayon`): el barrido de umbral × bootstrap × cientos de imágenes
  es la parte costosa; aquí Rust sí se justifica.
- **Paquete Python vía PyO3/maturin** (`pip install`) → uso en Jupyter; es lo que hará que la gente lo use y lo cite.
- CLI (`particert analyze carpeta/`). GUI sólo si hay tracción.

## 5. Validación (lo que lo hace citable)

1. **Imágenes sintéticas** con verdad conocida (tamaño, desenfoque, ruido, solapamiento): ¿la incertidumbre
   declarada cubre el valor real en ~95 % de los casos? (prueba de cobertura).
2. **Comparación con ImageJ** en las mismas imágenes.
3. **Datos públicos** (por verificar licencia y disponibilidad): datasets TEM de BAM (Rühle et al. 2021, Sci. Rep.),
   dataset SEM NFFA-Europe, imágenes de materiales de referencia NIST de oro si existen públicas.
4. **Caso de uso propio:** ZIF-8 de la tesis (sólo si no compromete datos no publicados).

## 6. Publicación

1. Preprint (arXiv / ChemRxiv) + Zenodo (sólo código, datos sintéticos, figuras; **sin manuscrito**).
2. Revista: JOSS (software, sin APC, muy citable) y/o un artículo corto de método
   (p. ej., Microscopy and Microanalysis, Nanoscale Advances, Beilstein J. Nanotechnol. — verificar APC).
3. Cuenta para SNII como software y como artículo.

## 7. Criterios Gate 1 (antes de escribir el paper)

- [ ] Nombre libre en PyPI/crates/GitHub.
- [ ] Prueba de cobertura en sintéticas: incertidumbre declarada cubre la verdad en 90–97 %.
- [ ] En ≥1 dataset público, el presupuesto muestra que un término "invisible" (umbral o definición de diámetro)
      es comparable o mayor que la desviación estándar que suele reportarse. **Si no, el mensaje del paper cambia.**
- [ ] Resultado idéntico al re-ejecutar (hash del certificado estable).

## Fuentes de la revisión

- AutoEM — https://www.researchgate.net/publication/333623997
- NanoPSD — https://www.sciencedirect.com/science/article/pii/S0927025626003009
- NPSize / guía TEM automatizada — https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12186846/
- NC-TEM Analyzer — https://www.sciencedirect.com/science/article/pii/S235271102600484X
- YOLO-OCR barra de escala — https://www.sciencedirect.com/science/article/abs/pii/S0950705125006240
- LLM + barra de escala (arXiv 2510.11260) — https://arxiv.org/pdf/2510.11260
- Validación TEM con presupuesto de incertidumbre (ParticleSizer) — https://pmc.ncbi.nlm.nih.gov/articles/PMC6679035/
- Conteo de partículas y regulación — https://www.nature.com/articles/s41598-025-92266-4
- ISO 21363:2020 — https://www.iso.org/obp/ui/#iso:std:iso:21363:ed-1:v1:en
- Rühle et al. 2021 Sci. Rep. — https://opus4.kobv.de/opus4-bam/files/52245/Ruehle_et_al_SciRep_2021_11_4942.pdf
- Comparación interlaboratorio TEM — https://www.researchgate.net/publication/260702647
