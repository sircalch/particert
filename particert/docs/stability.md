# What stays the same between versions

This lists what a script or another program can rely on. It applies from
schema 1.0; `python/tests/test_stability.py` fails when one of these changes.

## Certificates

Every certificate carries `tool`, `version` and `schema_version`.

| Written by | Schema | schema_version |
|---|---|---|
| `analyze` (command line, folders) | `schema/certificate.schema.json` | 1.0 |
| `analyze(..., fibres=True)` | `schema/fibre_certificate.schema.json` | 1.0 |
| line, area, threshold and grain tools | `schema/manual_certificate.schema.json` | 1.0 |
| `measure_points` | `schema/points.schema.json` | 1.0 |

Rules:

- A new field, or a new value of a list such as the budget sources, raises the
  second number (1.1). Read certificates ignoring fields you do not know.
- Removing or renaming a field, or changing its unit or meaning, raises the
  first number (2.0) and is listed in the changelog.
- The columns of `measurements.csv` follow the same rule.

Not covered: the text of `statement`, `warnings` and `basis`; the layout of the
HTML and PDF reports; the order of the fields.

## Python

`particert.analyze`, `report`, `certificate_pdf`; from `particert.manual`:
`measure_lines`, `measure_areas`, `scale_bar`, `write`, `report_html`;
`particert.points.measure_points`; `particert.threshold.measure_threshold`;
`particert.grains.measure_grains`;
`particert.cellpose_click.measure_areas_cellpose`.

Their names, parameters and defaults stay; new parameters come with a default
that keeps the old behaviour. Names starting with `_`, the parameters `choose`,
`label_image` and `second`, and other modules may change.

## What does change

The measured values. A better outline or a corrected uncertainty term gives
another number for the same image; the changelog says so, and `version` in the
certificate says which release made it. Repeat an old result by installing that
release.
