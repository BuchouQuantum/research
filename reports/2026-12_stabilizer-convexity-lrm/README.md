# Local Stabilizer Convexity Rigidity and the Long-Range Magic Boundary of Quantum Many-Body Ground States

| Field | Value |
| :--- | :--- |
| **Authors** | Shuaifan Cao |
| **Date** | 2026-12-19 |
| **Topic** | Quantum Error Correction / Quantum Computing & Complexity / Quantum Information |
| **Verification** | `[AI Blind-Reviewed]` `[Computationally Verified]` |
| **AI Review Score** | Median 6 / 8 (6 reviewers, Tier A) |
| **Premise Basis** | `None` |
| **Preprint / DOI** | *Pending* |

**Quick Links:** [`Full Paper PDF`](paper/main.pdf) · [`LaTeX Source`](paper/main.tex) · [`Executive Summary PDF (3 pp)`](summary/summary.pdf) · [`Review Record`](review/REVIEW_SUMMARY.md) · [`Verification Scripts`](scripts/)

---

## Abstract

Can non-stabilizerness ("magic") hidden from bounded-radius reduced density matrices sustain an extensive energy penalty $E_{\mathrm{stab}}(H)-E_0(H)=\Omega(n)$ against global stabilizer states? We answer negatively across commuting, gapped noncommuting, and gapless regimes on arbitrary bounded-degree graphs, including expanders, and locate the fixed-cardinality quantifier boundary of this rigidity while separating it from circuit-depth long-range magic. Our mechanism couples local stabilizer decompositions to remote steering and symplectic twirling. For arbitrary commuting local Hamiltonians (allowing frustration, degeneracy, and no spectral gap), exact radius-2 stabilizer convexity decomposes the ground space into a direct sum of locally generated stabilizer codes with $E_{\mathrm{stab}}(H)=E_0(H)$, while approximate convexity yields gap-free linear stability below an $n$-independent threshold. For uniformly gapped noncommuting low-energy bands with approximate error detection, we bound the stabilizer energy-density excess linearly in local magic and band error-detection error, with exponential decay in buffer radius. Replacing the gap by exterior mutual information yields a gapless pure-state bound—sharp at zero local magic—plus size-independent flat-spectrum stabilizer-projector collapse and an anti-flatness bound on buffered regions. These bounds certify local magic in the critical 1D transverse-field Ising and commuting $CCZ$ models and match an exact $\Theta(\min\{1,R\lambda\})$ perturbed toric-code crossover. Conversely, building on Property 1 of Anshu, Breuckmann, and Nirkhe for quantum Tanner codes, we construct a commuting family for any $k_0$ combining $\le k_0$-site maximal mixing, NLTS, $E_{\mathrm{stab}}-E_0=\Omega(n)$, and depth-1 preparation from a stabilizer state.

---

## Files in This Report

- [`paper/main.pdf`](paper/main.pdf) & [`paper/main.tex`](paper/main.tex) — Full manuscript PDF (31 pages) and self-contained LaTeX source.
- [`summary/summary.pdf`](summary/summary.pdf) & [`summary/summary.tex`](summary/summary.tex) — Standalone 3-page executive summary (zero proofs, all hypotheses preserved).
- [`review/REVIEW_SUMMARY.md`](review/REVIEW_SUMMARY.md) — Standalone final independent AI peer-review report (reviewer scoreboard, technical audit, and literature verification).
- [`scripts/`](scripts/) — Reproducible verification scripts and/or data.
- [`MANIFEST.sha256`](MANIFEST.sha256) — SHA-256 checksum manifest for all files.

---

## Independent AI Review & Evaluation

- **Review Protocol:** 6 independent blind reviewers (3× Gemini 4 Neon + 3× OpenAI Codex Astra `gpt-6.3-astra`), following [`standards/EVALUATION_RUBRIC.md`](../../standards/EVALUATION_RUBRIC.md)
- **Premise Basis:** `None`
- **Aggregate Score:** **Median 6 / 8** (Neon median: 5/8 [5–6]; Codex median: 6/8 [6–7]; overall range: 5–7; **Tier A**)

| Reviewer | Model | Audit Status | Premise Basis | Dimensions (Nov / Sig / Sco / Con) | Total (0–8) | Summary |
| :--- | :--- | :--- | :--- | :---: | :---: | :--- |
| **Neon-1** | Gemini 4 Neon | Audited | None | 2 / 1 / 2 / 1 | **6 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Neon-2** | Gemini 4 Neon | Audited | None | 2 / 1 / 1 / 1 | **5 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Neon-3** | Gemini 4 Neon | Audited | None | 2 / 1 / 1 / 1 | **5 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-1** | Codex Astra 6.3 Ultra | Audited | None | 2 / 1 / 2 / 2 | **7 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-2** | Codex Astra 6.3 Ultra | Audited | None | 2 / 1 / 2 / 1 | **6 / 8** | Independent blind mathematical and benchmark audit completed. |
| **Codex-3** | Codex Astra 6.3 Ultra | Audited | None | 2 / 1 / 2 / 1 | **6 / 8** | Independent blind mathematical and benchmark audit completed. |

See [`review/REVIEW_SUMMARY.md`](review/REVIEW_SUMMARY.md) for the complete public review record.

---

## Verification & Reproducibility

### Recompile Manuscript & Executive Summary (Safe, No Shell-Escape)
```bash
cd paper && latexmk -pdf -no-shell-escape -interaction=nonstopmode main.tex
cd ../summary && latexmk -pdf -no-shell-escape -interaction=nonstopmode summary.tex
```

### Verification Scripts
Included files: `scripts/results_summary.md`, `scripts/verify_paperB2.py`.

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
@misc{buchou2026_stabilizer_convexity_lrm,
  author       = {Shuaifan Cao},
  title        = {Local Stabilizer Convexity Rigidity and the Long-Range Magic Boundary of Quantum Many-Body Ground States},
  year         = {2026},
  howpublished = {Buchou Quantum Research Repository, \url{https://github.com/BuchouQuantum/research/tree/main/reports/2026-12_stabilizer-convexity-lrm}}
}
```
