# Arithmetic Monodromy, Motivic Galois Groups, and the Post-Minkowskian Transcendence Hierarchy for Binary Black-Hole Scattering

| Field | Value |
| :--- | :--- |
| **Authors** | Shuaifan Cao |
| **Date** | 2026-12-19 |
| **Topic** | Mathematical Physics / Arithmetic Geometry |
| **Verification** | `[AI Blind-Reviewed]` `[Computationally Verified]` |
| **AI Review Score** | Median 7 / 8 (6 reviewers, Tier A) |
| **Premise Basis** | `OpenAI Monodromy preprint (Dec 2026), Standing Hypothesis 1.1 (Theorem 7.3 period-orbit interface); the 27-dimensional Nori motivic Galois group and connected 2-adic arithmetic monodromy results are unconditional` |
| **Preprint / DOI** | *Pending* |

**Quick Links:** [`Full Paper PDF`](paper/main.pdf) · [`LaTeX Source`](paper/main.tex) · [`Executive Summary PDF (3 pp)`](summary/summary.pdf) · [`Review Record`](review/REVIEW_SUMMARY.md) · [`Verification Scripts`](scripts/)

---

## Abstract

Post-Minkowskian expansions of spinless binary black-hole scattering generate motives of rising Hodge weight: mixed Tate polylogarithms through $3\mathrm{PM}$ and in $4\mathrm{PM}$ radiated energy, a Legendre elliptic family at $4\mathrm{PM}$, a hypergeometric Calabi–Yau threefold $V_{x^4}^{1\mathrm{SF}}$ at $5\mathrm{PM}$-$1\mathrm{SF}$, and an Apéry K3 surface paired with a non-hypergeometric Calabi–Yau threefold $V_x^{2\mathrm{SF}}$ at $5\mathrm{PM}$-$2\mathrm{SF}$. Unconditionally, we construct smooth projective realizations and Nori motivic polarizations, prove a degree-$4$ Baikov correspondence with trivial residual twist $\eta = 1$, and continue rational Betti cycles across $\rho = 1-\gamma^2 = -1$. We likewise prove $4\mathrm{PM}$ positivity, Nesterenko/Chudnovsky transcendence, $5\mathrm{PM}$-$1\mathrm{SF}$ mirror non-vanishing on $(0,1)$, and a $5\mathrm{PM}$-$2\mathrm{SF}$ involution $I(x) = (1-x)/(1+x)$ enforcing $\mathcal{B}(f,g) = -1/(2\pi^3)$. Via a two-prime $\ell = 2$ local-spectral $\mathrm{GSp}_4$ criterion, cyclotomic-ratio Goursat separation, all-rational Apéry rigidity, and a $2$-adic Frattini–Hilbert sieve, we determine unconditionally the exact $27$-dimensional Nori motivic Galois group $\mathscr{G}$ and connected $2$-adic monodromy $\mathscr{G}_{\mathbb{Q}_2}$ of $M_{\mathrm{PM}}(x)$ on explicit dense congruence families of moduli $221$ and $1309$ and a height natural density $1$ locus in $(0,1)\cap\mathbb{Q}$, separate both $5\mathrm{PM}$ threefolds from the $4$-loop QFT banana motive at $x = 1/2$, and build a $5$-velocity $(\mathrm{Sp}_4)^{10}$ tower. Under a single Standing Period-Orbit Hypothesis—either or the classical mixed Nori Grothendieck Period Conjecture—we deduce zero-exception $4\mathrm{PM}$ physical transcendence and the five-level hierarchy over $F_{\mathrm{bg}}$; transcendence of full physical $5\mathrm{PM}$ observables remains open.

---

## Files in This Report

- [`paper/main.pdf`](paper/main.pdf) & [`paper/main.tex`](paper/main.tex) — Full manuscript PDF (53 pages) and self-contained LaTeX source.
- [`summary/summary.pdf`](summary/summary.pdf) & [`summary/summary.tex`](summary/summary.tex) — Standalone 3-page executive summary (zero proofs, all hypotheses preserved).
- [`review/REVIEW_SUMMARY.md`](review/REVIEW_SUMMARY.md) — Standalone final independent AI peer-review report (reviewer scoreboard, technical audit, and literature verification).
- [`scripts/`](scripts/) — Reproducible verification scripts and/or data.
- [`MANIFEST.sha256`](MANIFEST.sha256) — SHA-256 checksum manifest for all files.

---

## Independent AI Review & Evaluation

- **Review Protocol:** 6 independent blind reviewers (3× Gemini 4 Neon + 3× OpenAI Codex Astra `gpt-6.3-astra`), following [`standards/EVALUATION_RUBRIC.md`](../../standards/EVALUATION_RUBRIC.md)
- **Premise Basis:** `OpenAI Monodromy preprint (Dec 2026), Standing Hypothesis 1.1 (Theorem 7.3 period-orbit interface); the 27-dimensional Nori motivic Galois group and connected 2-adic arithmetic monodromy results are unconditional`
- **Aggregate Score:** **Median 7 / 8** (Neon median: 7/8 [6–7]; Codex median: 7/8 [6–7]; overall range: 6–7; **Tier A**)

| Reviewer | Model | Audit Status | Premise Basis | Dimensions (Nov / Sig / Sco / Con) | Total (0–8) | Summary |
| :--- | :--- | :--- | :--- | :---: | :---: | :--- |
| **Neon-1** | Gemini 4 Neon | Audited | Accepts cited OpenAI theorem(s) | 2 / 2 / 1 / 2 | **7 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Neon-2** | Gemini 4 Neon | Audited | Accepts cited OpenAI theorem(s) | 2 / 2 / 1 / 2 | **7 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Neon-3** | Gemini 4 Neon | Audited | Accepts cited OpenAI theorem(s) | 2 / 2 / 1 / 1 | **6 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-1** | Codex Astra 6.3 Ultra | Audited | Accepts cited OpenAI theorem(s) | 2 / 1 / 1 / 2 | **6 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-2** | Codex Astra 6.3 Ultra | Audited | Accepts cited OpenAI theorem(s) | 2 / 1 / 2 / 2 | **7 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-3** | Codex Astra 6.3 Ultra | Audited | Accepts cited OpenAI theorem(s) | 2 / 1 / 2 / 2 | **7 / 8** | Independent blind mathematical and benchmark audit completed. |

See [`review/REVIEW_SUMMARY.md`](review/REVIEW_SUMMARY.md) for the complete public review record.

---

## Verification & Reproducibility

### Recompile Manuscript & Executive Summary (Safe, No Shell-Escape)
```bash
cd paper && latexmk -pdf -no-shell-escape -interaction=nonstopmode main.tex
cd ../summary && latexmk -pdf -no-shell-escape -interaction=nonstopmode summary.tex
```

### Verification Scripts
Included files: `scripts/README.md`, `scripts/certificate.json`, `scripts/classes.py`, `scripts/details.json`, `scripts/local_tests.py`, `scripts/models.py`, `scripts/ratios.py`, `scripts/results_summary.md`, `scripts/run_verify.py`, `scripts/traces.py`, `scripts/verify.py`, `scripts/verify_full_hierarchy.py`.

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
@misc{buchou2026_pm_black_hole_transcendence,
  author       = {Shuaifan Cao},
  title        = {Arithmetic Monodromy, Motivic Galois Groups, and the Post-Minkowskian Transcendence Hierarchy for Binary Black-Hole Scattering},
  year         = {2026},
  howpublished = {Buchou Quantum Research Repository, \url{https://github.com/BuchouQuantum/research/tree/main/reports/2026-12_pm-black-hole-transcendence}}
}
```
