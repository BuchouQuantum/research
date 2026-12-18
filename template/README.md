# Title of Note or Paper

| Field | Value |
| :--- | :--- |
| **Authors** | Author One, Author Two |
| **Date** | YYYY-MM-DD |
| **Topic** | e.g., Quantum Error Correction / Mathematical Physics / Quantum Complexity |
| **Verification** | `[Lean 4 Verified]` / `[Numerically Verified]` / `[Analytical Preprint]` |
| **Preprint / DOI** | *Pending (or arXiv / Zenodo DOI link)* |

---

## Abstract

Provide a concise 1-paragraph summary of the problem addressed, the core mathematical or physical mechanism, and the main theorem or quantitative conclusion.

---

## Main Results

- **Result 1 (Theorem / Proposition / Bound):** Crisp statement of the result.
- **Result 2 (Implication / Comparison):** How it improves upon or resolves the target open question.

Files in this directory:
- [`paper.pdf`](paper.pdf) — Full manuscript / technical note.
- [`tex/`](tex/) — LaTeX sources.
- [`lean/`](lean/) — Lean 4 formalization (if applicable).
- [`scripts/`](scripts/) — Verification scripts (if applicable).

---

## Verification & Reproducibility

Describe how the claims were verified and how a reader can check them locally.

For Lean 4 formalizations:
```bash
cd lean
lake exe cache get || true
lake build
```

For numerical or symbolic scripts:
```bash
python3 scripts/verify.py
```

---

## AI-Assistance Disclosure

State clearly which portions (if any) used AI assistance (e.g., conjecture search, proof drafting, Lean 4 formalization, or LaTeX formatting), and confirm that the listed authors independently checked all mathematical statements, derivations, and verification artifacts.

---

## Citation

```bibtex
@misc{buchou2026_<short_slug>,
  author       = {Author One and Author Two},
  title        = {Title of Note or Paper},
  year         = {2026},
  howpublished = {Buchou Quantum Research Repository, \url{https://github.com/BuchouQuantum/research/tree/main/reports/YYYY-MM_<short-slug>}}
}
```
