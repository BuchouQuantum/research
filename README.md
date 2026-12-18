# Buchou Quantum Research

[![Code & Lean: Apache-2.0](https://img.shields.io/badge/Code%20%26%20Lean-Apache--2.0-blue.svg)](LICENSE)
[![Papers & Notes: CC-BY-4.0](https://img.shields.io/badge/Papers%20%26%20Notes-CC--BY--4.0-lightgrey.svg)](LICENSE-DOCS)
[![CI](https://github.com/BuchouQuantum/research/actions/workflows/ci.yml/badge.svg)](https://github.com/BuchouQuantum/research/actions/workflows/ci.yml)

An open repository of standalone research notes, preprints, verification artifacts, and Lean 4 formalizations in **quantum error correction**, **mathematical physics**, and **quantum complexity**, maintained by **Shanghai Buchou Quantum Technology Co., Ltd.**

---

## Research Catalog

| Date | Topic | Title & Report | Verification | Links |
| :--- | :--- | :--- | :--- | :--- |
| *Pending* | — | *First entries will be added via pull request from [`template/`](template/).* | — | — |

---

## Verification Status Badges

Every entry under [`reports/`](reports/) must explicitly declare one primary verification level in its `README.md`:

- **`[Lean 4 Verified]`**: All claimed theorems in `lean/` compile cleanly via `lake build` with `0` `sorry` / `admit` axioms (verified automatically by GitHub Actions).
- **`[Numerically Verified]`**: Analytic bounds or algebraic constructions are backed by reproducible, self-contained verification scripts or exact test suites in `scripts/`.
- **`[Analytical Preprint]`**: Human-verified mathematical derivation and LaTeX manuscript/note (`paper.pdf` + `tex/`), with all AI-assisted steps audited by the listed authors.

---

## Adding a Report (Quick Start)

1. Copy the template into a dated slug folder under `reports/`:
   ```bash
   cp -r template/ reports/YYYY-MM_<short-slug>/
   ```
2. Add your compiled `paper.pdf`, LaTeX source (`tex/`), optional Lean 4 project (`lean/`), and verification scripts (`scripts/`), then fill out `reports/YYYY-MM_<short-slug>/README.md`.
3. Validate locally and open a pull request to `main`:
   ```bash
   python3 scripts/validate_reports.py
   ```
See [`CONTRIBUTING.md`](CONTRIBUTING.md) for the full folder specification, hygiene checklist, and review workflow.

---

## Zenodo DOI & Archival Releases

For citable timestamps prior to or alongside arXiv posting, maintainers cut a tagged GitHub Release (e.g., `v2026.12-<short-slug>`) linked to **Zenodo** to mint an immutable DOI for the release snapshot. Individual entries may list their Zenodo DOI or arXiv identifier directly in the catalog table above.

---

## Dual License

- **Code, scripts, and Lean 4 formalizations (`*.lean`, `*.py`, `*.cpp`, `*.cu`, etc.):** Licensed under the **Apache License 2.0** ([`LICENSE`](LICENSE)).
- **Manuscripts, PDFs, LaTeX sources, figures, and prose notes:** Licensed under the **Creative Commons Attribution 4.0 International License (CC-BY-4.0)** ([`LICENSE-DOCS`](LICENSE-DOCS)).
