# Relative periods and algebraic independence across loop orders in the equal-mass banana family

| Field | Value |
| :--- | :--- |
| **Authors** | Shuaifan Cao |
| **Date** | 2026-12-19 |
| **Topic** | Mathematical Physics / Arithmetic Geometry |
| **Verification** | `[AI Blind-Reviewed]` `[Computationally Verified]` |
| **AI Review Score** | Median 7 / 8 (6 reviewers, Tier A) |
| **Premise Basis** | `OpenAI Monodromy preprint (Dec 2026), Theorem 2.1 (thm:period-orbit / Section M1 period-orbit interface); structural Picard--Vessiot and arithmetic monodromy results are unconditional` |
| **Preprint / DOI** | *Pending* |

**Quick Links:** [`Full Paper PDF`](paper/main.pdf) · [`LaTeX Source`](paper/main.tex) · [`Executive Summary PDF (3 pp)`](summary/summary.pdf) · [`Review Record`](review/REVIEW_SUMMARY.md) · [`Verification Scripts`](scripts/)

---

## Abstract

We establish the functional and arithmetic independence of equal-mass banana Feynman amplitudes at all loop orders $L\ge 2$ in two and four dimensions. All geometric models, monodromy and differential Galois theorems, $2$-adic arithmetic-group certifications, and four-dimensional differential identities are proved unconditionally; all numerical transcendence and algebraic independence results follow under the standing external hypothesis of OpenAI's period orbit bound. Over $\overline{\mathbb{C}(t)}$, we compute the Picard–Vessiot groups and exact relation ideals of all two- and four-dimensional cut and causal master integrals, and prove that $\{2,3\}$ is the unique pair of distinct loop orders admitting a cross-loop curve-pullback correspondence among banana pure cut systems, excluding five versus four loops despite $\mathrm{Spin}_5\cong\mathrm{Sp}_4$. Numerically, on dense joint Hilbert sets above threshold, the causal integral and its first $L-1$ derivatives at $r$ rational points give $rL$ algebraically independent values over mixed Tate, lower-loop banana, and arbitrary fixed-weight pure geometric periods. Coupling tame specialization at infinity with single-prime Frobenius maximal-torus certificates and global determinant characters eliminates Hilbert quantifiers through seven loops, including Calabi–Yau sixfolds, yielding a universal simultaneous sequence across $2\le L\le 7$. Finally, an all-loop $D=4-2\epsilon$ dimensional shift with explicit left inverse and nowhere-vanishing closed-form jet determinant transfers the hierarchy and even-loop and three-loop transcendence at all real algebraic parameters above threshold to physical four-dimensional renormalized amplitudes in fixed-mass $\overline{\mathrm{MS}}$ and covariant local scalar schemes with mixed-Tate counterterms.

---

## Files in This Report

- [`paper/main.pdf`](paper/main.pdf) & [`paper/main.tex`](paper/main.tex) — Full manuscript PDF (106 pages) and self-contained LaTeX source.
- [`summary/summary.pdf`](summary/summary.pdf) & [`summary/summary.tex`](summary/summary.tex) — Standalone 3-page executive summary (zero proofs, all hypotheses preserved).
- [`review/REVIEW_SUMMARY.md`](review/REVIEW_SUMMARY.md) — Standalone final independent AI peer-review report (reviewer scoreboard, technical audit, and literature verification).
- [`scripts/`](scripts/) — Reproducible verification scripts and/or data.
- [`MANIFEST.sha256`](MANIFEST.sha256) — SHA-256 checksum manifest for all files.

---

## Independent AI Review & Evaluation

- **Review Protocol:** 6 independent blind reviewers (3× Gemini 4 Neon + 3× OpenAI Codex Astra `gpt-6.3-astra`), following [`standards/EVALUATION_RUBRIC.md`](../../standards/EVALUATION_RUBRIC.md)
- **Premise Basis:** `OpenAI Monodromy preprint (Dec 2026), Theorem 2.1 (thm:period-orbit / Section M1 period-orbit interface); structural Picard--Vessiot and arithmetic monodromy results are unconditional`
- **Aggregate Score:** **Median 7 / 8** (Neon median: 7/8 [6–7]; Codex median: 7/8 [7–7]; overall range: 6–7; **Tier A**)

| Reviewer | Model | Audit Status | Premise Basis | Dimensions (Nov / Sig / Sco / Con) | Total (0–8) | Summary |
| :--- | :--- | :--- | :--- | :---: | :---: | :--- |
| **Neon-1** | Gemini 4 Neon | Audited | Accepts cited OpenAI theorem(s) | 2 / 2 / 1 / 2 | **7 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Neon-2** | Gemini 4 Neon | Audited | Accepts cited OpenAI theorem(s) | 2 / 2 / 1 / 2 | **7 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Neon-3** | Gemini 4 Neon | Audited | Accepts cited OpenAI theorem(s) | 2 / 2 / 1 / 1 | **6 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-1** | Codex Astra 6.3 Ultra | Audited | Accepts cited OpenAI theorem(s) | 2 / 2 / 1 / 2 | **7 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-2** | Codex Astra 6.3 Ultra | Audited | Accepts cited OpenAI theorem(s) | 2 / 2 / 1 / 2 | **7 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-3** | Codex Astra 6.3 Ultra | Audited | Accepts cited OpenAI theorem(s) | 2 / 2 / 1 / 2 | **7 / 8** | Independent blind mathematical and benchmark audit completed. |

See [`review/REVIEW_SUMMARY.md`](review/REVIEW_SUMMARY.md) for the complete public review record.

---

## Verification & Reproducibility

### Recompile Manuscript & Executive Summary (Safe, No Shell-Escape)
```bash
cd paper && latexmk -pdf -no-shell-escape -interaction=nonstopmode main.tex
cd ../summary && latexmk -pdf -no-shell-escape -interaction=nonstopmode summary.tex
```

### Verification Scripts
Included files: `scripts/certificate.py`, `scripts/certificate.txt`, `scripts/coarea.csv`, `scripts/coarea.py`, `scripts/cut_check.py`, `scripts/cut_check.txt`, `scripts/dim_shift_4d.py`, `scripts/dim_shift_4d.txt`, `scripts/elliptic.py`, `scripts/elliptic.txt`, `scripts/five_loop_cert.py`, `scripts/five_loop_cert.txt`.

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
@misc{buchou2026_banana_relative_periods,
  author       = {Shuaifan Cao},
  title        = {Relative periods and algebraic independence across loop orders in the equal-mass banana family},
  year         = {2026},
  howpublished = {Buchou Quantum Research Repository, \url{https://github.com/BuchouQuantum/research/tree/main/reports/2026-12_banana-relative-periods}}
}
```
