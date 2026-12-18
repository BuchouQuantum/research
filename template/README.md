# Title of Manuscript or Technical Note

| Field | Value |
| :--- | :--- |
| **Authors** | Author Name |
| **Date** | YYYY-MM-DD |
| **Topic** | Quantum Error Correction / Quantum Computing / Mathematical Physics |
| **Verification** | `[AI Blind-Reviewed]` `[Computationally Verified]` *(select all that apply)* |
| **AI Review Score** | *e.g., Median 7.0 / 8 (6 reviewers, Tier A) — or N/A if unreviewed* |
| **Premise Basis** | `None` *(or exact OpenAI public preprint & theorem IDs)* |
| **Preprint / DOI** | *Pending (or arXiv / Zenodo DOI link)* |

**Quick Links:** [`Full Paper PDF`](paper/main.pdf) · [`LaTeX Source`](paper/main.tex) · [`Executive Summary PDF (1–3 pp)`](summary/summary.pdf) · [`Review Record`](review/REVIEW_SUMMARY.md)

---

## Abstract

Provide a concise one-paragraph summary of the problem addressed, the core mathematical or physical mechanism, and the headline conclusion.

---

## Main Results

- **Result 1 (Theorem / Proposition / Bound):** Crisp, high-level statement of the main result (full formal statements and hypotheses appear in [`paper/main.pdf`](paper/main.pdf) and optionally [`summary/summary.pdf`](summary/summary.pdf)).
- **Result 2 (Implication / Comparison):** Quantitative or structural comparison against the strongest prior results.

Files in this directory:
- [`paper/main.pdf`](paper/main.pdf) & [`paper/main.tex`](paper/main.tex) — Full manuscript PDF and self-contained LaTeX source *(required)*.
- [`summary/summary.pdf`](summary/summary.pdf) & [`summary/summary.tex`](summary/summary.tex) — Standalone 1–3 page executive summary with zero proofs *(recommended; optional)*.
- [`review/REVIEW_SUMMARY.md`](review/REVIEW_SUMMARY.md) — Desensitized independent AI review record *(recommended; optional)*.
- [`scripts/`](scripts/) — Reproducible verification scripts and/or datasets *(mandatory if referenced in the paper; optional otherwise)*.
- [`lean/`](lean/) — Lean 4 formalization project *(optional)*.
- [`MANIFEST.sha256`](MANIFEST.sha256) — SHA-256 checksum manifest *(recommended; optional)*.

---

## Independent AI Review & Evaluation

*(Optional section; recommended for flagship releases following [`standards/EVALUATION_RUBRIC.md`](../../standards/EVALUATION_RUBRIC.md). Remove if unreviewed.)*

- **Review Protocol:** 6 independent blind reviewers (3× Gemini 4 Neon + 3× OpenAI Codex Astra `gpt-6.3-astra`)
- **Premise Basis:** `None` *(or exact OpenAI public preprint title, commit/date, and theorem IDs; scores below reflect accepting the cited theorem(s))*
- **Aggregate Score:** **Median X.X / 8** (Neon median: X.X/8 [min–max]; Codex median: X.X/8 [min–max]; overall range: min–max)

| Reviewer | Model | Audit Status | Premise Basis | Dimensions (Nov / Sig / Sco / Con) | Total (0–8) | Concise Summary |
| :--- | :--- | :--- | :--- | :---: | :---: | :--- |
| **Neon-1** | Gemini 4 Neon | Audited | None | 0 / 0 / 0 / 0 | **0 / 8** | One-sentence assessment. |
| **Neon-2** | Gemini 4 Neon | Audited | None | 0 / 0 / 0 / 0 | **0 / 8** | One-sentence assessment. |
| **Neon-3** | Gemini 4 Neon | Audited | None | 0 / 0 / 0 / 0 | **0 / 8** | One-sentence assessment. |
| **Codex-1** | Codex Astra 6.3 Ultra | Audited | None | 0 / 0 / 0 / 0 | **0 / 8** | One-sentence assessment. |
| **Codex-2** | Codex Astra 6.3 Ultra | Audited | None | 0 / 0 / 0 / 0 | **0 / 8** | One-sentence assessment. |
| **Codex-3** | Codex Astra 6.3 Ultra | Audited | None | 0 / 0 / 0 / 0 | **0 / 8** | One-sentence assessment. |

See [`review/REVIEW_SUMMARY.md`](review/REVIEW_SUMMARY.md) for the complete public review summary.

---

## Verification & Reproducibility

### Recompile Manuscript & Executive Summary (Safe, No Shell-Escape)
```bash
cd paper && latexmk -pdf -no-shell-escape -interaction=nonstopmode main.tex
# If summary/ is included:
cd ../summary && latexmk -pdf -no-shell-escape -interaction=nonstopmode summary.tex
```

### Run Verification Scripts (If Included)
```bash
python3 scripts/verify.py
```

### Verify Lean 4 Formalization (If Included)
```bash
cd lean
lake exe cache get || true
lake build
```

### Verify File Integrity (If `MANIFEST.sha256` Is Included)
```bash
shasum -a 256 -c MANIFEST.sha256
```

---

## AI-Assistance Disclosure

During the preparation of this work, the authors used AI-assisted reasoning and coding tools (Google Gemini and OpenAI Codex) to assist with proof exploration, auxiliary symbolic and numerical verification scripts, and LaTeX editing. All mathematical statements, proofs, references, and verification code were independently reviewed and verified by the authors, who take full responsibility for the content of the manuscript.

---

## Citation

```bibtex
@misc{buchou2026_<short_slug>,
  author       = {Author Name},
  title        = {Title of Manuscript or Technical Note},
  year         = {2026},
  howpublished = {Buchou Quantum Research Repository, \url{https://github.com/BuchouQuantum/research/tree/main/reports/YYYY-MM_<short_slug>}}
}
```
