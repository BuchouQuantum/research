# Report Packaging, Verification & Compliance Specification

This specification defines the unified directory structure, mandatory vs. recommended components, reproducibility requirements, and automated CI checks for every entry under `reports/` in `BuchouQuantum/research`.

---

## 1. Directory Naming & Unified Layout

Each standalone research report lives in a dated slug directory under `reports/` matching `YYYY-MM_<short-slug>` (lowercase alphanumeric characters, `_`, or `-` after the `YYYY-MM_` prefix):

```text
reports/YYYY-MM_<short-slug>/
├── README.md                    # REQUIRED: metadata card, concise summary, review table, reproduction, AI disclosure, BibTeX
├── paper/                       # REQUIRED: full human-readable manuscript
│   ├── main.pdf                 # REQUIRED: compiled full manuscript PDF (>= 1 page)
│   ├── main.tex                 # REQUIRED: self-contained LaTeX source (plus local refs.bib / figures/)
│   └── ...
├── summary/                     # RECOMMENDED (optional): standalone 1–3 page executive summary (zero proofs)
│   ├── summary.pdf              # If present: strictly 1–3 pages, self-contained, full assumptions preserved
│   └── summary.tex              # LaTeX source for summary.pdf
├── review/                      # RECOMMENDED (optional): public desensitized AI review record
│   └── REVIEW_SUMMARY.md        # Structured multi-model scores, exact Premise Basis, concise critiques
├── scripts/                     # MANDATORY if paper relies on code or data; optional for purely analytical papers
│   └── ...                      # Reproducible verification scripts (.py, .cpp, etc.) and/or supporting data
├── lean/                        # OPTIONAL: Lean 4 formalization project (lakefile.*, *.lean; 0 sorry/admit)
└── MANIFEST.sha256              # RECOMMENDED (optional): SHA-256 checksums for all files in the report directory
```

---

## 2. Required vs. Recommended Policy ("Relaxed Gate, Strict When Present")

To keep the repository welcoming for diverse contributions while holding our own flagship releases to a uniform high bar:

| Component | Repository CI Requirement | Strict Checks Applied When Present |
| :--- | :--- | :--- |
| `README.md` | **Required** | Must include `Authors`, `Date`, `Topic`, `Verification`, non-empty `## Abstract` or `## Main Results`, non-empty `## Verification` (or `## Verification & Reproducibility`), and non-empty `## AI-Assistance Disclosure`. |
| `paper/main.pdf` & `paper/main.tex` | **Required (both)** | `main.pdf` must be a valid PDF ($\ge 1$ page); `main.tex` must be valid UTF-8 LaTeX free of `\write18`, parent/absolute path includes, and unresolved placeholders. |
| `summary/` (`summary.pdf`, `summary.tex`) | **Recommended (optional)** | Contributors may alternatively present full conclusions directly in `README.md`. When `summary/summary.pdf` is provided, CI enforces **1–3 pages** and valid PDF structure. |
| `review/REVIEW_SUMMARY.md` | **Recommended (optional)** | Recommended standard: 3× Gemini 4 Neon + 3× OpenAI Codex Astra independent blind review (any panel size permitted if disclosed). When present, must state explicit `Premise Basis` (`None` or exact OpenAI public theorem citation) and valid single-track `0–8` reviewer scores. |
| `scripts/` (and optional `data/`) | **Mandatory whenever the paper explicitly references code or data**; optional otherwise | Must be self-contained, free of secrets/host paths, and accompanied by exact reproduction commands in `README.md`. |
| `lean/` | **Optional** | When `*.lean` files are present (and `Status: WIP` is not declared in `README.md`), CI enforces `0` `sorry`/`admit` tokens and runs `lake build` cleanly. |
| `MANIFEST.sha256` | **Recommended (optional)** | When present, CI verifies strict SHA-256 format and exact match against every file in the report directory (excluding `MANIFEST.sha256` itself). |

---

## 3. Clean Division Between `README.md` and `summary/summary.pdf`

To avoid duplication while maximizing usability for both web browsers and busy specialists:

- **`README.md` (Web Landing Card):** Keep concise and scannable—metadata table, 1-paragraph high-level abstract, 3–5 crisp bullet takeaways, compact AI review table (if reviewed), direct links to PDFs/code, exact reproduction commands, AI-Assistance Disclosure, and BibTeX.
- **`summary/summary.pdf` (Recommended for Long Manuscripts):** A standalone **1–3 page**, **zero-proof** LaTeX executive brief for collaborators and domain experts. It must define minimal core notation, state every main theorem with **all hypotheses, quantifiers, and scope boundaries intact** (never drop qualifiers for brevity), include a concise comparison table against strongest prior work, and summarize verification status and open boundaries. Short Letter-length papers (4–5 pages) may omit `summary/`.

---

## 4. Verification Badges

Each report's `README.md` declares all applicable badges (combinable):

- **`[AI Blind-Reviewed]`**: Audited by independent blind AI reviewers with scores recorded in `review/REVIEW_SUMMARY.md` (recommended: 3× Gemini 4 Neon + 3× OpenAI Codex Astra).
- **`[Lean 4 Verified]`**: Formalized theorems in `lean/` compile via `lake build` with `0` `sorry` / `admit` axioms (CI-checked).
- **`[Computationally Verified]`**: Analytic bounds, enumerations, or constructions backed by reproducible scripts/data in `scripts/`.
- **`[Analytical Preprint]`**: Human-verified mathematical derivation and LaTeX manuscript (`paper/main.pdf` + `paper/main.tex`) without companion verification code.

---

## 5. Privacy, Safety & Hygiene Rules (CI-Enforced)

Every report directory is automatically scanned by `scripts/validate_reports.py`:

1. **No Secrets or Credentials:** Zero private keys, GitHub tokens (`ghp_`, `github_pat_`, `gho_`), cloud keys, or internal lab IPs (`10.10.x.x`).
2. **No Host Paths:** Zero absolute local paths (`/Users/...`, `/home/...`, `C:\Users\...`) in any text, LaTeX, Markdown, script, or Lean file.
3. **No Internal Workflow Artifacts:** Zero internal lab infrastructure names, internal configuration files, private ticket/session identifiers, or raw internal review drafts.
4. **No Unresolved Placeholders:** Zero `[CITATION NEEDED]` or `[TBD]` markers anywhere, and zero standalone `TODO` markers in `.tex` or `.md` files.
5. **No Build Junk:** Never commit LaTeX auxiliary files (`.aux`, `.log`, `.out`, `.fls`, `.fdb_latexmk`, `.synctex.gz`, `.bbl`, `.blg`, `.toc`), `.lake/`, `__pycache__/`, or `.DS_Store`.
6. **Catalog Synchronization:** Every `reports/YYYY-MM_<short-slug>/` directory must have a corresponding entry in the root [`README.md`](../README.md) **Research Catalog** table with no broken report links.
7. **Safe LaTeX Reproducibility:** Manuscripts in `paper/` and `summary/` must compile cleanly with `-no-shell-escape` and self-contained relative paths only.
