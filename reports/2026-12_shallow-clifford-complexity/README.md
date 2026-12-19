# Universal Approximate Stabilizer Rank and a Complete Classification of Shallow-Circuit Clifford Complexity

| Field | Value |
| :--- | :--- |
| **Authors** | Shuaifan Cao |
| **Date** | 2026-12-19 |
| **Topic** | Quantum Error Correction / Quantum Computing & Complexity / Quantum Information |
| **Verification** | `[AI Blind-Reviewed]` `[Computationally Verified]` |
| **AI Review Score** | Median 7 / 8 (6 reviewers, Tier A) |
| **Premise Basis** | `OpenAI Arithmetic Tensor Geometry preprint (Dec 2026), Hypothesis H; all structural circuit-depth, local-to-global, and lower-bound results outside Hypothesis H are unconditional` |
| **Preprint / DOI** | *Pending* |

**Quick Links:** [`Full Paper PDF`](paper/main.pdf) · [`LaTeX Source`](paper/main.tex) · [`Executive Summary PDF (3 pp)`](summary/summary.pdf) · [`Review Record`](review/REVIEW_SUMMARY.md) · [`Verification Scripts`](scripts/)

---

## Abstract

Determining when a bounded-depth, bounded-arity quantum circuit or noisy state requires exponentially many stabilizer or Clifford terms at fixed positive approximation error—and when subexponential representations exist even in operator and diamond norms—is a central problem in near-Clifford simulation. Our exponential lower bounds hold conditionally on OpenAI's preprint *Arithmetic tensor geometry* (`[ATG]`), entering modularly via a single-state overlap premise (Hypothesis H) for all main classifications and directly for three specialized bounds; every reduction, near-quadratic bound, strong-norm converse, and distillation obstruction is proved unconditionally. Starting from a dimension-free fifth-moment magic-extraction inequality, we build a universal heterogeneous overlap engine, an unconditional four-way equivalence, and a coded $\mathrm{CCZ}$/$T$ witness. This yields exact five-way classifications of shallow unitaries, static isometries, and two adaptive stabilizer-LDPC regimes across Choi, Hilbert–Schmidt, operator, and diamond norms, accompanied by unconditional stabilizer-entropy equivalences and $\Omega(n^2/\log n)$ lower bounds. We further classify $\mathrm{QFT}/\mathrm{AQFT}$, bounded-degree $\mathrm{IQP}$, Haar brickwork, one-layer $\mathrm{QAOA}$, and vanishing-angle weak rotations, establishing exact $\Theta(np\log(1/p))$ logarithmic scaling alongside an unconditional affine-geometry $W_d^{\otimes h}$ bound. Finally, we prove a sharp single-qubit stabilizer-octahedron phase transition throughout $\|r\|_1>1$ without assuming distillability, an unconditional $m\le 8$ distillation closure theorem, and an unconditional $\Omega(n^2/\log n)$ bound for every fixed multiqubit mixed state outside the stabilizer polytope.

---

## Files in This Report

- [`paper/main.pdf`](paper/main.pdf) & [`paper/main.tex`](paper/main.tex) — Full manuscript PDF (49 pages) and self-contained LaTeX source.
- [`summary/summary.pdf`](summary/summary.pdf) & [`summary/summary.tex`](summary/summary.tex) — Standalone 3-page executive summary (zero proofs, all hypotheses preserved).
- [`review/REVIEW_SUMMARY.md`](review/REVIEW_SUMMARY.md) — Standalone final independent AI peer-review report (reviewer scoreboard, technical audit, and literature verification).
- [`scripts/`](scripts/) — Reproducible verification scripts and/or data.
- [`MANIFEST.sha256`](MANIFEST.sha256) — SHA-256 checksum manifest for all files.

---

## Independent AI Review & Evaluation

- **Review Protocol:** 6 independent blind reviewers (3× Gemini 4 Neon + 3× OpenAI Codex Astra `gpt-6.3-astra`), following [`standards/EVALUATION_RUBRIC.md`](../../standards/EVALUATION_RUBRIC.md)
- **Premise Basis:** `OpenAI Arithmetic Tensor Geometry preprint (Dec 2026), Hypothesis H; all structural circuit-depth, local-to-global, and lower-bound results outside Hypothesis H are unconditional`
- **Aggregate Score:** **Median 7 / 8** (Neon median: 6/8 [6–7]; Codex median: 7/8 [7–8]; overall range: 6–8; **Tier A**)

| Reviewer | Model | Audit Status | Premise Basis | Dimensions (Nov / Sig / Sco / Con) | Total (0–8) | Summary |
| :--- | :--- | :--- | :--- | :---: | :---: | :--- |
| **Neon-1** | Gemini 4 Neon | Audited | Accepts cited OpenAI theorem(s) | 2 / 2 / 2 / 1 | **7 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Neon-2** | Gemini 4 Neon | Audited | Accepts cited OpenAI theorem(s) | 2 / 1 / 2 / 1 | **6 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Neon-3** | Gemini 4 Neon | Audited | Accepts cited OpenAI theorem(s) | 2 / 1 / 2 / 1 | **6 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-1** | Codex Astra 6.3 Ultra | Audited | Accepts cited OpenAI theorem(s) | 2 / 2 / 1 / 2 | **7 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-2** | Codex Astra 6.3 Ultra | Audited | Accepts cited OpenAI theorem(s) | 2 / 2 / 2 / 2 | **8 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-3** | Codex Astra 6.3 Ultra | Audited | Accepts cited OpenAI theorem(s) | 2 / 2 / 2 / 1 | **7 / 8** | Independent blind mathematical and benchmark audit completed. |

See [`review/REVIEW_SUMMARY.md`](review/REVIEW_SUMMARY.md) for the complete public review record.

---

## Verification & Reproducibility

### Recompile Manuscript & Executive Summary (Safe, No Shell-Escape)
```bash
cd paper && latexmk -pdf -no-shell-escape -interaction=nonstopmode main.tex
cd ../summary && latexmk -pdf -no-shell-escape -interaction=nonstopmode summary.tex
```

### Verification Scripts
Included files: `scripts/verify_distill_m8.cpp`, `scripts/verify_paperA.py`.

### File Integrity
```bash
shasum -a 256 -c MANIFEST.sha256
```

---

## AI-Assistance Disclosure

During the preparation of this work, the authors used AI-assisted reasoning and coding tools (Google Gemini and OpenAI Codex) to assist with proof exploration, auxiliary symbolic and numerical verification scripts, and LaTeX editing. All mathematical statements, proofs, references, and verification code were independently reviewed and verified by the authors, who take full responsibility for the content of the manuscript.

---

## Citation

```bibtex
@misc{buchou2026_shallow_clifford_complexity,
  author       = {Shuaifan Cao},
  title        = {Universal Approximate Stabilizer Rank and a Complete Classification of Shallow-Circuit Clifford Complexity},
  year         = {2026},
  howpublished = {Buchou Quantum Research Repository, \url{https://github.com/BuchouQuantum/research/tree/main/reports/2026-12_shallow-clifford-complexity}}
}
```
