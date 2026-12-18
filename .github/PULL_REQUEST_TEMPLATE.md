## Summary

- **Report directory:** `reports/YYYY-MM_<short-slug>/`
- **Topic:** *(e.g., Quantum Error Correction / Mathematical Physics / Quantum Complexity)*
- **Verification level:** `[Lean 4 Verified]` / `[Numerically Verified]` / `[Analytical Preprint]`

## Checklist

- [ ] Directory uses `reports/YYYY-MM_<short-slug>/` and follows `template/`
- [ ] `README.md` includes Authors, Date, Topic, Verification badge, Abstract, and AI-Assistance Disclosure
- [ ] Root `README.md` Research Catalog table updated with a row for this report
- [ ] Lean 4 proofs build cleanly with `0` `sorry` / `admit` (if applicable)
- [ ] `python3 scripts/validate_reports.py` passes locally
- [ ] Confirmed no secrets, internal IPs, hostnames, or unreleased private code are included
