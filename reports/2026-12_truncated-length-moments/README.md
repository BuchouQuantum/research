# Truncated Length Moments for Quantum Codes and Complete Extraction Windows

| Field | Value |
| :--- | :--- |
| **Authors** | Shuaifan Cao |
| **Date** | 2026-12-19 |
| **Topic** | Quantum Error Correction / Quantum Computing & Complexity |
| **Verification** | `[AI Blind-Reviewed]` `[Computationally Verified]` |
| **AI Review Score** | Median 6.5 / 8 (6 reviewers, Tier A) |
| **Premise Basis** | `None` |
| **Preprint / DOI** | *Pending* |

**Quick Links:** [`Full Paper PDF`](paper/main.pdf) · [`LaTeX Source`](paper/main.tex) · [`Executive Summary PDF (3 pp)`](summary/summary.pdf) · [`Review Record`](review/REVIEW_SUMMARY.md) · [`Verification Scripts`](scripts/)

---

## Abstract

Surpassing the Bravyi–Poulin–Terhal locality bounds in $D \ge 2$ spatial dimensions requires nonlocal connectivity, yet realistic architectures combine interactions across multiple length scales and execute adaptive or dynamical syndrome extraction. Untruncated length moments are easily dominated by sparse ultra-long bridges even though any single interaction can remove only a bounded number of qubits from a geometric partition, while single-threshold and static-reference bounds miss multi-scale budgets and dynamical schedules. Here we introduce per-edge truncated length moments $Q_1$ and $Q_2$, capping each interaction's normalized length cost at unity before summation, to prove logarithm-free tradeoffs in every dimension $D \ge 2$. We establish a first-moment law for static subsystem codes and extend it, via an odd-slice spacetime reduction obeying $d_F \le d_W \le d_{\mathrm{cut}} = d_{\mathrm{slab}}$, to every protected reachable fine-record complete branch of adaptive Clifford and Pauli-measurement circuits, where complete extraction depth multiplies effective spatial density directly. For static stabilizer codes, a scale-decaying weighted dyadic hole-accounting partition paired with two independent samples and ABC cleaning yields dual $Q_1$ and $Q_2$ bounds, a strictly stronger closed-neighborhood exception-removal inequality, and simultaneous all-dimensional thresholds. We construct matching static, dynamic, pure-measurement, and folded square-complex families in all $D \ge 2$, separate constant control period $P \le 5$ from extensive complete depth $T_{\min} = \Theta(N)$ via a local 2D conveyor, derive bridge-budget, stacked-wiring, and thickness constraints, and exhibit connected layouts separating truncated moments from single-threshold, coarse-split, and all positive ordinary-moment tests.

---

## Files in This Report

- [`paper/main.pdf`](paper/main.pdf) & [`paper/main.tex`](paper/main.tex) — Full manuscript PDF (29 pages) and self-contained LaTeX source.
- [`summary/summary.pdf`](summary/summary.pdf) & [`summary/summary.tex`](summary/summary.tex) — Standalone 3-page executive summary (zero proofs, all hypotheses preserved).
- [`review/REVIEW_SUMMARY.md`](review/REVIEW_SUMMARY.md) — Standalone final independent AI peer-review report (reviewer scoreboard, technical audit, and literature verification).
- [`scripts/`](scripts/) — Reproducible verification scripts and/or data.
- [`MANIFEST.sha256`](MANIFEST.sha256) — SHA-256 checksum manifest for all files.

---

## Independent AI Review & Evaluation

- **Review Protocol:** 6 independent blind reviewers (3× Gemini 4 Neon + 3× OpenAI Codex Astra `gpt-6.3-astra`), following [`standards/EVALUATION_RUBRIC.md`](../../standards/EVALUATION_RUBRIC.md)
- **Premise Basis:** `None`
- **Aggregate Score:** **Median 6.5 / 8** (Neon median: 6/8 [5–6]; Codex median: 7/8 [7–7]; overall range: 5–7; **Tier A**)

| Reviewer | Model | Audit Status | Premise Basis | Dimensions (Nov / Sig / Sco / Con) | Total (0–8) | Summary |
| :--- | :--- | :--- | :--- | :---: | :---: | :--- |
| **Neon-1** | Gemini 4 Neon | Audited | None | 2 / 2 / 1 / 1 | **6 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Neon-2** | Gemini 4 Neon | Audited | None | 2 / 2 / 1 / 1 | **6 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Neon-3** | Gemini 4 Neon | Audited | None | 2 / 1 / 1 / 1 | **5 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-1** | Codex Astra 6.3 Ultra | Audited | None | 2 / 2 / 2 / 1 | **7 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-2** | Codex Astra 6.3 Ultra | Audited | None | 2 / 2 / 2 / 1 | **7 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-3** | Codex Astra 6.3 Ultra | Audited | None | 2 / 2 / 2 / 1 | **7 / 8** | Independent blind mathematical and benchmark audit completed. |

See [`review/REVIEW_SUMMARY.md`](review/REVIEW_SUMMARY.md) for the complete public review record.

---

## Verification & Reproducibility

### Recompile Manuscript & Executive Summary (Safe, No Shell-Escape)
```bash
cd paper && latexmk -pdf -no-shell-escape -interaction=nonstopmode main.tex
cd ../summary && latexmk -pdf -no-shell-escape -interaction=nonstopmode summary.tex
```

### Verification Scripts
Included files: `scripts/run_verify.py`.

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
@misc{buchou2026_truncated_length_moments,
  author       = {Shuaifan Cao},
  title        = {Truncated Length Moments for Quantum Codes and Complete Extraction Windows},
  year         = {2026},
  howpublished = {Buchou Quantum Research Repository, \url{https://github.com/BuchouQuantum/research/tree/main/reports/2026-12_truncated-length-moments}}
}
```
