# Buchou Quantum Research

[![Code & Lean: Apache-2.0](https://img.shields.io/badge/Code%20%26%20Lean-Apache--2.0-blue.svg)](LICENSE)
[![Papers & Notes: CC-BY-4.0](https://img.shields.io/badge/Papers%20%26%20Notes-CC--BY--4.0-lightgrey.svg)](LICENSE-DOCS)
[![CI](https://github.com/BuchouQuantum/research/actions/workflows/ci.yml/badge.svg)](https://github.com/BuchouQuantum/research/actions/workflows/ci.yml)

An open repository of standalone research manuscripts, executive summaries, independent multi-model AI review records, reproducible verification artifacts, and optional Lean 4 formalizations in **quantum error correction**, **quantum computing**, **quantum information**, **mathematical physics**, and **pure mathematics**, maintained by **Shanghai Buchou Quantum Technology Co., Ltd.**

---

## Research Catalog

| Date | Topic | Title & Links | AI Review Score | Verification |
| :--- | :--- | :--- | :---: | :--- |
| *Pending* | — | *First entries will be added via pull request from [`template/`](template/).* | — | — |

---

## Evaluation Standards & Methodology

All published review scores and packaging conventions follow our public repository standards under [`standards/`](standards/):

- **[`standards/EVALUATION_RUBRIC.md`](standards/EVALUATION_RUBRIC.md)** — Four-dimensional 0–8 scoring rubric, five-tier historical scale (S/A/B/C/D), recommended independent blind multi-model review protocol (3× Gemini 4 Neon + 3× OpenAI Codex Astra), and single-score external premise policy.
- **[`standards/JOURNAL_BENCHMARKS.md`](standards/JOURNAL_BENCHMARKS.md)** — Authoritative journal-by-journal benchmark table (*Nature*, *Nature Physics*, *PRX*, *PRX Quantum*, *PRL*, *CMP*, *JHEP*, *Inventiones* / *Duke* / *Ann. Math.*, *Quantum*, *IEEE TIT*).
- **[`standards/REPORT_SPEC.md`](standards/REPORT_SPEC.md)** — Unified report layout (`paper/` + `README.md` required; `summary/`, `review/`, `scripts/`, `lean/`, `MANIFEST.sha256` recommended/optional; mandatory `scripts/` whenever a paper relies on code or data) and CI compliance rules.

---

## Verification Badges

Each entry under [`reports/`](reports/) declares all applicable verification badges in its `README.md` (badges may be combined):

- **`[AI Blind-Reviewed]`**: Audited by independent blind AI reviewers with scores and exact `Premise Basis` recorded in `review/REVIEW_SUMMARY.md` (recommended: 3× Gemini 4 Neon + 3× OpenAI Codex Astra).
- **`[Lean 4 Verified]`**: All claimed theorems in `lean/` compile cleanly via `lake build` with `0` `sorry` / `admit` axioms (verified automatically by GitHub Actions).
- **`[Computationally Verified]`**: Analytic bounds, algebraic constructions, or combinatorial certificates backed by reproducible verification scripts and/or data in `scripts/`.
- **`[Analytical Preprint]`**: Human-verified mathematical derivation and LaTeX manuscript (`paper/main.pdf` + `paper/main.tex`) without companion verification code.

---

## Adding a Report (Quick Start)

1. Copy the template into a dated slug folder under `reports/`:
   ```bash
   cp -r template/ reports/YYYY-MM_<short-slug>/
   ```
2. Add your required full manuscript (`paper/main.pdf` and `paper/main.tex`), fill out `README.md`, and include recommended artifacts as applicable (`summary/summary.pdf` + `summary/summary.tex`, `review/REVIEW_SUMMARY.md`, `scripts/` whenever code or data is referenced, optional `lean/`, and `MANIFEST.sha256`).
3. Add a corresponding row to the **Research Catalog** table above, validate locally, and open a pull request to `main`:
   ```bash
   python3 scripts/validate_reports.py
   ```

See [`CONTRIBUTING.md`](CONTRIBUTING.md) and [`standards/REPORT_SPEC.md`](standards/REPORT_SPEC.md) for the complete specification and PR checklist.

---

## Zenodo DOI & Archival Releases

For citable timestamps prior to or alongside arXiv posting, maintainers cut a tagged GitHub Release (e.g., `v2026.12-<short-slug>`) linked to **Zenodo** to mint an immutable DOI for the release snapshot. Individual entries may list their Zenodo DOI or arXiv identifier directly in the catalog table above.

---

## Dual License

- **Code, scripts, and Lean 4 formalizations (`*.lean`, `*.py`, `*.cpp`, `*.cu`, etc.):** Licensed under the **Apache License 2.0** ([`LICENSE`](LICENSE)).
- **Manuscripts, PDFs, LaTeX sources, figures, and prose notes:** Licensed under the **Creative Commons Attribution 4.0 International License (CC-BY-4.0)** ([`LICENSE-DOCS`](LICENSE-DOCS)).
