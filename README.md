# PartiCert

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25140351.svg)](https://doi.org/10.5281/zenodo.25140351)
[![PyPI](https://img.shields.io/pypi/v/particert)](https://pypi.org/project/particert/)
[![crates.io](https://img.shields.io/crates/v/particert)](https://crates.io/crates/particert)

SEM/TEM nanoparticle sizing with an automatic uncertainty budget and a reproducible
measurement certificate (Rust core, CLI and Python bindings).

- [`particert/`](particert/README.md) — the software: features, usage, validation results, limitations
- [`validation/`](validation/) — synthetic coverage test and the comparison against the BAM TiO2 SEM dataset
  (the dataset itself is not redistributed here; see the scripts for how to obtain it)

Install: `pip install particert` (Python) or `cargo install particert` (command line).

License: MIT. Citation metadata: [`CITATION.cff`](CITATION.cff).
