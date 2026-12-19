# Finite-Block Quantum Reliability of Bosonic Gaussian Channels

| Field | Value |
| :--- | :--- |
| **Authors** | Shuaifan Cao |
| **Date** | 2026-12-19 |
| **Topic** | Quantum Information |
| **Verification** | `[AI Blind-Reviewed]` `[Computationally Verified]` |
| **AI Review Score** | Median 6 / 8 (6 reviewers, Tier A) |
| **Premise Basis** | `None` |
| **Preprint / DOI** | *Pending* |

**Quick Links:** [`Full Paper PDF`](paper/main.pdf) · [`LaTeX Source`](paper/main.tex) · [`Executive Summary PDF (3 pp)`](summary/summary.pdf) · [`Review Record`](review/REVIEW_SUMMARY.md) · [`Verification Scripts`](scripts/)

---

## Abstract

Quantum capacities govern asymptotic rates, leaving open how reliably a $K$-dimensional system is transmitted across $m$ fixed bosonic modes below capacity and which resource limits that error. For unassisted transmission across all phase-preserving, phase-insensitive bosonic Gaussian channels with arbitrary normal encoders and deterministic joint decoders, we prove that high-reliability negative log entanglement infidelity scales as $\Theta(m/(vD))$ even at infinite energy, with $D=K^{1/m}$ and compensated variance $v>0$, matched by one noise-independent smooth-comb isometry per $(m,K)$ of energy $O(mD)$. Neyman–Pearson transposition bounds sharpen pure additive Gaussian noise for all $v>0$ to unit large-$m$ constant below threshold, while hexagonal-lattice codes and a Laguerre converse bracket an unconstrained single-mode pure-loss qubit within a factor of $1.364$. Across heterogeneous modes, high-reliability scaling follows a convex water-filling law achieved without pre-shared entanglement via block-internal quantum secret sharing. Under a noise-uniform bound $\operatorname{Tr}[\rho_A\mathrm{e}^{\lambda N^\beta}]\le M$, a $\beta_c=1/2$ transition separates subcritical exponential scaling at sufficiently large $M$ from polynomial collapse along canonical paths, unified by a static local Weyl criterion. Fixing mean energy and cutoff $N\le N_{\max}$ forces $N_{\max}=\Omega(v^{-2})$ for exponential reliability—matched in order by pre-filtered truncation whenever a positive-radius smooth comb fits—versus $\Theta(p^{-2s})$ for direct projection of explicit Gevrey-$s$ combs along power-law schedules under pure loss $p$. Finally, a mode-independent pure-loss ceiling separates low-rate fixed-fidelity and full-exponent energies, while equal-energy Gaussian-damped Gottesman–Kitaev–Preskill comparisons contrast infinite-support comb advantages with nonmonotone finite-Fock crossovers.

---

## Files in This Report

- [`paper/main.pdf`](paper/main.pdf) & [`paper/main.tex`](paper/main.tex) — Full manuscript PDF (41 pages) and self-contained LaTeX source.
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
| **Neon-1** | Gemini 4 Neon | Audited | None | 2 / 2 / 1 / 1 | **6 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Neon-2** | Gemini 4 Neon | Audited | None | 2 / 2 / 1 / 1 | **6 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Neon-3** | Gemini 4 Neon | Audited | None | 2 / 1 / 2 / 1 | **6 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-1** | Codex Astra 6.3 Ultra | Audited | None | 2 / 2 / 1 / 2 | **7 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-2** | Codex Astra 6.3 Ultra | Audited | None | 2 / 1 / 1 / 2 | **6 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-3** | Codex Astra 6.3 Ultra | Audited | None | 2 / 2 / 1 / 2 | **7 / 8** | Independent blind mathematical and benchmark audit completed. |

See [`review/REVIEW_SUMMARY.md`](review/REVIEW_SUMMARY.md) for the complete public review record.

---

## Verification & Reproducibility

### Recompile Manuscript & Executive Summary (Safe, No Shell-Escape)
```bash
cd paper && latexmk -pdf -no-shell-escape -interaction=nonstopmode main.tex
cd ../summary && latexmk -pdf -no-shell-escape -interaction=nonstopmode summary.tex
```

### Verification Scripts
Included files: `scripts/generate_figures.py`, `scripts/gkp_comparison.py`, `scripts/run_verify.py`.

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
@misc{buchou2026_bosonic_gaussian_reliability,
  author       = {Shuaifan Cao},
  title        = {Finite-Block Quantum Reliability of Bosonic Gaussian Channels},
  year         = {2026},
  howpublished = {Buchou Quantum Research Repository, \url{https://github.com/BuchouQuantum/research/tree/main/reports/2026-12_bosonic-gaussian-reliability}}
}
```
