# Contributing to `BuchouQuantum/research`

Every public manuscript, technical note, verification artifact, or Lean 4 formalization lives in a self-contained directory under `reports/` and merges to `main` via pull request.

See [`standards/`](standards/) for the full evaluation rubric ([`EVALUATION_RUBRIC.md`](standards/EVALUATION_RUBRIC.md)), journal benchmarks ([`JOURNAL_BENCHMARKS.md`](standards/JOURNAL_BENCHMARKS.md)), and report packaging specification ([`REPORT_SPEC.md`](standards/REPORT_SPEC.md)).

---

## 1. Directory Convention

Create one directory per result using the naming pattern `YYYY-MM_<short-slug>` (lowercase letters, digits, underscores, or hyphens after the date prefix):

```text
reports/2026-12_<short-slug>/
├── README.md                # REQUIRED: metadata card, concise abstract/results, review summary, reproduction, AI disclosure, BibTeX
├── paper/                   # REQUIRED: full manuscript (both PDF and LaTeX source are required)
│   ├── main.pdf             # REQUIRED: compiled full manuscript PDF
│   └── main.tex             # REQUIRED: self-contained LaTeX source (+ local refs.bib / figures/)
├── summary/                 # RECOMMENDED (optional): standalone 1–3 page executive summary (zero proofs)
│   ├── summary.pdf          # Validated as 1–3 pages if present
│   └── summary.tex
├── review/                  # RECOMMENDED (optional): desensitized public AI review summary
│   └── REVIEW_SUMMARY.md
├── scripts/                 # MANDATORY if paper explicitly references code or data; optional otherwise
├── lean/                    # OPTIONAL: Lean 4 project (lakefile.lean / lakefile.toml, *.lean)
└── MANIFEST.sha256          # RECOMMENDED (optional): SHA-256 checksum manifest (verified end-to-end if present)
```

- **Required at CI level:** `README.md`, `paper/main.pdf`, and `paper/main.tex`.
- **Recommended / Optional at CI level:** `summary/`, `review/REVIEW_SUMMARY.md`, `scripts/`, `lean/`, and `MANIFEST.sha256`. Contributors may omit `summary/` and place their full summary directly in `README.md`. However, **whenever a recommended component is present, CI enforces its full schema and quality checks** (e.g., 1–3 pages for `summary/summary.pdf`, valid single-score format for `review/REVIEW_SUMMARY.md`, checksum integrity for `MANIFEST.sha256`).
- **Mandatory Code & Data Policy:** If the manuscript explicitly cites computational verification scripts, numerical experiments, enumerations, or datasets, the reproducible code and/or data **must** be published under `scripts/` (and `data/` if needed) with clear reproduction commands in `README.md`.

---

## 2. Metadata, Independent AI Review & AI-Assistance Disclosure

Each `reports/YYYY-MM_<short-slug>/README.md` must be written in **English** and include:
- **Authors** (real author names responsible for auditing the result), **Date**, **Topic**, and applicable **Verification** badges (`[AI Blind-Reviewed]`, `[Lean 4 Verified]`, `[Computationally Verified]`, and/or `[Analytical Preprint]`).
- **`## Abstract`** (and/or **`## Main Results`**) summarizing the problem, core mechanism, and headline conclusions concisely.
- **`## Verification & Reproducibility`** explaining how a reader can recompile the PDFs (using `-no-shell-escape`) and reproduce any verification scripts or Lean builds.
- **`## AI-Assistance Disclosure`** transparently stating which parts involved AI assistance and confirming that the listed authors independently checked all mathematical statements, proofs, references, and verification code.
- **`## Citation`** providing a ready-to-use BibTeX entry.

### Independent AI Review Conventions (`review/REVIEW_SUMMARY.md`)

- **Recommended Panel:** 6 independent blind reviewers (**3× Gemini 4 Neon + 3× OpenAI Codex Astra `gpt-6.3-astra`**) following [`standards/EVALUATION_RUBRIC.md`](standards/EVALUATION_RUBRIC.md). Alternative panel sizes or models are permitted when transparently disclosed.
- **`Premise Basis` Rule:**
  - If the manuscript relies only on standard peer-reviewed mathematics/physics, write `Premise Basis: None`.
  - If the manuscript invokes publicly released OpenAI mathematical theorem(s), specify the **exact OpenAI preprint title, source repository/commit/date, and theorem/proposition identifiers**.
- **Single-Score Reporting:** When a report relies on cited OpenAI public theorem(s), publish **only the single score evaluated under accepting those cited theorem(s) as valid premises** (alongside each individual reviewer's breakdown and aggregate median/range).
- **Desensitization:** Never upload raw internal review drafts, internal workflow identifiers, draft-revision chatter, venue tactics, or unannounced follow-up research ideas.

---

## 3. Lean 4 Standards (Optional)

- Lean 4 formalizations are optional. When `lean/` is included, proofs must build cleanly with `lake build` and contain **zero** `sorry` or `admit` occurrences (checked automatically by `.github/workflows/ci.yml` and `scripts/validate_reports.py`).
- If you intentionally share an incomplete formalization as work in progress, declare `Status: WIP` explicitly in the report `README.md` and document every remaining gap.

---

## 4. Pre-PR Privacy, IP & Sanity Checks

Before opening a pull request, verify:
1. **English-only public files** with zero internal workflow identifiers or raw internal drafts.
2. **No secrets, host paths, or build junk:** No API keys, tokens, private keys, internal IPs, `/Users/...` or `/home/...` paths, `[CITATION NEEDED]` / `[TBD]` / `TODO` placeholders, LaTeX build intermediates (`.aux`, `.log`, `.fls`, etc.), or `.lake/`.
3. **Code & data completeness:** Every script or dataset cited in `paper/main.tex` is publicly included under `scripts/` and reproducible.
4. **License consent:** All listed authors approve public release under `CC-BY-4.0` (manuscripts/notes) and `Apache-2.0` (code/Lean).
5. **Local validator passes:**
   ```bash
   python3 scripts/validate_reports.py
   ```
6. Add a row to the **Research Catalog** table in the root [`README.md`](README.md) pointing to your new `reports/YYYY-MM_<short-slug>/` folder.
