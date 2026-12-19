# Fermionic Gaussian Rank across Jordan--Wigner Orders, Tree Encodings, and Topological Codes

| Field | Value |
| :--- | :--- |
| **Authors** | Shuaifan Cao |
| **Date** | 2026-12-19 |
| **Topic** | Quantum Error Correction / Quantum Computing & Complexity / Quantum Many-Body Physics |
| **Verification** | `[AI Blind-Reviewed]` `[Computationally Verified]` |
| **AI Review Score** | Median 6 / 8 (6 reviewers, Tier A) |
| **Premise Basis** | `None` |
| **Preprint / DOI** | *Pending* |

**Quick Links:** [`Full Paper PDF`](paper/main.pdf) · [`LaTeX Source`](paper/main.tex) · [`Executive Summary PDF (3 pp)`](summary/summary.pdf) · [`Review Record`](review/REVIEW_SUMMARY.md) · [`Verification Scripts`](scripts/)

---

## Abstract

Free-fermion decompositions underpin classical simulation of matchgate circuits, yet their power depends acutely on the fermion-to-qubit mapping: qubit reordering alone can collapse fixed-order fermionic Gaussian rank exponentially. Here we establish unconditional, encoding-independent lower bounds on fermionic Gaussian rank, extent, variational energy, and coherent mixed-encoding complexity across all $n!$ Jordan–Wigner orderings and permuted Fenwick Bravyi–Kitaev and balanced ternary-tree encodings. Our proof architecture pairs Majorana orbit-dimension counting with quotient-space collision bounds that absorb arbitrary stabilizer degeneracy, alongside check-incidence peeling, odd-intersection covariance rigidity, and commuting register projections enabled by two-copy exterior-purity hypercontractivity. As consequences, asymptotically good stabilizer codes enforce $2^{\Omega(n)}$ low-energy rank under every Jordan–Wigner and permuted tree encoding, while bounded-degree hypergraph-product codes obey exact bidirectional Jordan–Wigner rank scaling in their useful checks. On a periodic $L\times L$ torus, local Cliffords separate the two-dimensional CSS toric code, which enforces $2^{\Omega(L^2)}$ rank in every ordering, from Wen's plaquette model: its optimal ground rank drops to $2^{\Theta(L)}$ with exact all-order single-Gaussian energy $L/2$ at large even $L$, yet jumps back to $2^{\Omega(L^2)}$ under misaligned orders. Coherent mixed-encoding superpositions similarly face exponential extent and growing-order rank barriers. Finally, small-angle or sparse full-$T$ disjoint-check rotations unify Chernoff no low-energy stabilizer states and linear relative entropy of magic—saturated at $\theta=\pi/8$ on single-qubit $X$-check sums—with all Gaussian barriers, while every statewise average-energy obstruction survives weak non-commuting local perturbations.

---

## Files in This Report

- [`paper/main.pdf`](paper/main.pdf) & [`paper/main.tex`](paper/main.tex) — Full manuscript PDF (40 pages) and self-contained LaTeX source.
- [`summary/summary.pdf`](summary/summary.pdf) & [`summary/summary.tex`](summary/summary.tex) — Standalone 3-page executive summary (zero proofs, all hypotheses preserved).
- [`review/REVIEW_SUMMARY.md`](review/REVIEW_SUMMARY.md) — Standalone final independent AI peer-review report (reviewer scoreboard, technical audit, and literature verification).
- [`scripts/`](scripts/) — Reproducible verification scripts and/or data.
- [`MANIFEST.sha256`](MANIFEST.sha256) — SHA-256 checksum manifest for all files.

---

## Independent AI Review & Evaluation

- **Review Protocol:** 6 independent blind reviewers (3× Gemini 4 Neon + 3× OpenAI Codex Astra `gpt-6.3-astra`), following [`standards/EVALUATION_RUBRIC.md`](../../standards/EVALUATION_RUBRIC.md)
- **Premise Basis:** `None`
- **Aggregate Score:** **Median 6 / 8** (Neon median: 6/8 [6–6]; Codex median: 7/8 [6–7]; overall range: 6–7; **Tier A**)

| Reviewer | Model | Audit Status | Premise Basis | Dimensions (Nov / Sig / Sco / Con) | Total (0–8) | Summary |
| :--- | :--- | :--- | :--- | :---: | :---: | :--- |
| **Neon-1** | Gemini 4 Neon | Audited | None | 2 / 1 / 2 / 1 | **6 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Neon-2** | Gemini 4 Neon | Audited | None | 2 / 1 / 2 / 1 | **6 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Neon-3** | Gemini 4 Neon | Audited | None | 2 / 1 / 2 / 1 | **6 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-1** | Codex Astra 6.3 Ultra | Audited | None | 2 / 1 / 2 / 2 | **7 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-2** | Codex Astra 6.3 Ultra | Audited | None | 2 / 1 / 2 / 1 | **6 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-3** | Codex Astra 6.3 Ultra | Audited | None | 2 / 1 / 2 / 2 | **7 / 8** | Independent blind mathematical and benchmark audit completed. |

See [`review/REVIEW_SUMMARY.md`](review/REVIEW_SUMMARY.md) for the complete public review record.

---

## Verification & Reproducibility

### Recompile Manuscript & Executive Summary (Safe, No Shell-Escape)
```bash
cd paper && latexmk -pdf -no-shell-escape -interaction=nonstopmode main.tex
cd ../summary && latexmk -pdf -no-shell-escape -interaction=nonstopmode summary.tex
```

### Verification Scripts
Included files: `scripts/verify_results.py`.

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
@misc{buchou2026_fermionic_gaussian_rank,
  author       = {Shuaifan Cao},
  title        = {Fermionic Gaussian Rank across Jordan--Wigner Orders, Tree Encodings, and Topological Codes},
  year         = {2026},
  howpublished = {Buchou Quantum Research Repository, \url{https://github.com/BuchouQuantum/research/tree/main/reports/2026-12_fermionic-gaussian-rank}}
}
```
