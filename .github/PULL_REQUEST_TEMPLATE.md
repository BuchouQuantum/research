## Summary

- **Report directory:** `reports/YYYY-MM_<short-slug>/`
- **Topic:** *(e.g., Quantum Error Correction / Quantum Computing / Mathematical Physics)*
- **Verification badges:** *(e.g., `[AI Blind-Reviewed]` `[Computationally Verified]` / `[Lean 4 Verified]` / `[Analytical Preprint]`)*
- **AI Review Score & Premise Basis:** *(e.g., `Median 7.0/8 (6 reviewers), Premise Basis: None` or exact OpenAI theorem citation)*

## Checklist

- [ ] Directory uses `reports/YYYY-MM_<short-slug>/` and follows [`standards/REPORT_SPEC.md`](standards/REPORT_SPEC.md)
- [ ] **Required files present:** `README.md`, `paper/main.pdf`, and `paper/main.tex` (all English, compiles cleanly with `-no-shell-escape`)
- [ ] **Code & data mandate:** If the paper explicitly relies on code or data, reproducible verification code/data is publicly included in `scripts/` with reproduction commands in `README.md`
- [ ] **Recommended artifacts checked (if included):** `summary/summary.pdf` is 1–3 pages (zero proofs, all hypotheses intact); `review/REVIEW_SUMMARY.md` uses single-score reporting with exact `Premise Basis` (`None` or specific OpenAI theorem IDs) and contains zero internal workflow details or unannounced follow-up ideas; `MANIFEST.sha256` matches all files
- [ ] Lean 4 proofs build cleanly with `0` `sorry` / `admit` (if `lean/` is included)
- [ ] Root `README.md` **Research Catalog** table updated with a row for this report
- [ ] `python3 scripts/validate_reports.py` passes locally
- [ ] Confirmed all authors approve dual-license release (`CC-BY-4.0` for papers/notes, `Apache-2.0` for code/Lean) and zero secrets, host paths, placeholders, or internal artifacts are present
