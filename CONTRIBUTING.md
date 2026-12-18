# Contributing to `BuchouQuantum/research`

Every public note, preprint, or Lean 4 formalization lives in a self-contained directory under `reports/` and merges to `main` via pull request.

## 1. Directory Convention

Create one directory per result using the naming pattern `YYYY-MM_<short-slug>` (lowercase letters, digits, underscores, or hyphens after the date prefix):

```text
reports/2026-12_<short-slug>/
├── README.md        # Required: metadata table, abstract, main results, verification, AI disclosure, BibTeX
├── paper.pdf        # Compiled manuscript / research note (recommended)
├── tex/             # LaTeX source files (main.tex, refs.bib, figures/)
├── lean/            # Optional Lean 4 project (lakefile.lean / lakefile.toml, *.lean)
└── scripts/         # Optional numerical/symbolic verification scripts
```

## 2. Metadata & AI-Assistance Disclosure

Each `reports/YYYY-MM_<short-slug>/README.md` must include:
- **Authors** (real author names responsible for auditing the result), **Date**, **Topic**, and **Verification** badge (`[Lean 4 Verified]`, `[Numerically Verified]`, or `[Analytical Preprint]`).
- **`## Abstract`** (or **`## Main Results`**) summarizing the theorem, bound, or physical result clearly.
- **`## Verification`** explaining how a reader can reproduce the Lean build, numerical check, or proof audit.
- **`## AI-Assistance Disclosure`** transparently stating which parts (e.g., conjecture generation, proof search, Lean formalization, LaTeX drafting) involved AI tools and confirming human verification.

## 3. Lean 4 Standards

- Formalized proofs must build cleanly with `lake build` and contain **zero** `sorry` or `admit` occurrences (checked automatically by `.github/workflows/ci.yml` and `scripts/validate_reports.py`).
- If you intentionally share an incomplete formalization as work in progress, declare `Status: WIP` explicitly in the report `README.md` and note every remaining gap.

## 4. Pre-PR Privacy, IP & Sanity Checks

Before opening a pull request, verify:
1. **No secrets or internal infrastructure:** No API keys, tokens, SSH configs, internal IP addresses, private hostnames, or internal cluster paths.
2. **Scope check:** Only publish standalone results approved for public release (do not upload unreleased private project codebases).
3. **Local validator passes:**
   ```bash
   python3 scripts/validate_reports.py
   ```
4. Add a row to the **Research Catalog** table in the root [`README.md`](README.md) pointing to your new `reports/YYYY-MM_<short-slug>/` folder.
