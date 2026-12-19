#!/usr/bin/env python3
"""Unit tests for scripts/validate_reports.py."""

from __future__ import annotations

import hashlib
import shutil
import tempfile
import unittest
from pathlib import Path

import validate_reports as vr


def make_minimal_pdf(num_pages: int) -> bytes:
    """Create a valid minimal multi-page PDF readable by both pdfinfo and fallback parser."""
    kids = " ".join(f"{3 + i} 0 R" for i in range(num_pages))
    objs: list[bytes] = [
        b"1 0 obj\n<< /Type /Catalog /Pages 2 0 R >>\nendobj\n",
        f"2 0 obj\n<< /Type /Pages /Kids [{kids}] /Count {num_pages} >>\nendobj\n".encode("ascii"),
    ]
    for i in range(num_pages):
        objs.append(
            f"{3 + i} 0 obj\n<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] >>\nendobj\n".encode("ascii")
        )
    buf = bytearray(b"%PDF-1.4\n")
    offsets = [0]
    for obj in objs:
        offsets.append(len(buf))
        buf.extend(obj)
    xref_pos = len(buf)
    buf.extend(f"xref\n0 {len(objs) + 1}\n".encode("ascii"))
    buf.extend(b"0000000000 65535 f \n")
    for off in offsets[1:]:
        buf.extend(f"{off:010d} 00000 n \n".encode("ascii"))
    buf.extend(
        f"trailer\n<< /Size {len(objs) + 1} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode("ascii")
    )
    return bytes(buf)


def build_manifest(report_dir: Path) -> str:
    rows = []
    for p in sorted(report_dir.rglob("*")):
        if not p.is_file() or p.name in ("MANIFEST.sha256", ".gitkeep"):
            continue
        rel = p.relative_to(report_dir).as_posix()
        dig = hashlib.sha256(p.read_bytes()).hexdigest()
        rows.append(f"{dig}  {rel}\n")
    return "".join(rows)


class ValidateReportsTest(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory(prefix="buchou-val-")
        self.root = Path(self._tmp.name)
        (self.root / "reports").mkdir()
        (self.root / "standards").mkdir()
        (self.root / "template").mkdir()
        for rel in vr.REQUIRED_STANDARD_DOCS:
            fp = self.root / rel
            fp.parent.mkdir(parents=True, exist_ok=True)
            fp.write_text("# Clean Doc\n", encoding="utf-8")
        (self.root / "README.md").write_text("# Repo\n\n## Research Catalog\n", encoding="utf-8")

    def tearDown(self) -> None:
        self._tmp.cleanup()

    def _add_valid_report(
        self,
        slug: str = "2026-12_demo-note",
        with_summary: bool = False,
        summary_pages: int = 2,
        with_review: bool = False,
        with_manifest: bool = False,
        register_catalog: bool = True,
    ) -> Path:
        rdir = self.root / "reports" / slug
        (rdir / "paper").mkdir(parents=True)
        (rdir / "README.md").write_text(
            "# Demo Note\n\n"
            "| Field | Value |\n| --- | --- |\n| **Authors** | Shuaifan Cao |\n\n"
            "## Abstract\nConcise rigorous summary.\n\n"
            "## Verification & Reproducibility\nCompile with latexmk -no-shell-escape.\n\n"
            "## AI-Assistance Disclosure\nAll results verified by the authors.\n",
            encoding="utf-8",
        )
        (rdir / "paper" / "main.tex").write_text(
            "\\documentclass{article}\n\\begin{document}\nHello.\n\\end{document}\n",
            encoding="utf-8",
        )
        (rdir / "paper" / "main.pdf").write_bytes(make_minimal_pdf(5))

        if with_summary:
            (rdir / "summary").mkdir()
            (rdir / "summary" / "summary.tex").write_text(
                "\\documentclass{article}\n\\begin{document}\nBrief.\n\\end{document}\n",
                encoding="utf-8",
            )
            (rdir / "summary" / "summary.pdf").write_bytes(make_minimal_pdf(summary_pages))

        if with_review:
            (rdir / "review").mkdir()
            (rdir / "review" / "REVIEW_SUMMARY.md").write_text(
                "# Independent AI Review Summary\n\n"
                "- **Premise Basis:** `None`\n\n"
                "| Reviewer | Model | Audit Status | Premise Basis | Dimensions | Total (0–8) | Summary |\n"
                "| :--- | :--- | :--- | :--- | :---: | :---: | :--- |\n"
                "| **Neon-1** | Gemini 4 Neon | Audited | None | 2 / 2 / 1 / 1 | **6 / 8** | Solid result. |\n",
                encoding="utf-8",
            )

        if with_manifest:
            (rdir / "MANIFEST.sha256").write_text(build_manifest(rdir), encoding="utf-8")

        if register_catalog:
            rm = self.root / "README.md"
            rm.write_text(
                rm.read_text(encoding="utf-8") + f"| 2026-12 | QEC | [Demo](reports/{slug}/) | 6.0/8 | `[AI Blind-Reviewed]` |\n",
                encoding="utf-8",
            )
        return rdir

    def test_minimal_required_only_passes(self) -> None:
        self._add_valid_report(with_summary=False, with_review=False, with_manifest=False)
        errs, cnt = vr.validate_repository(self.root)
        self.assertEqual(errs, [])
        self.assertEqual(cnt, 1)

    def test_full_template_passes(self) -> None:
        self._add_valid_report(with_summary=True, summary_pages=3, with_review=True, with_manifest=True)
        errs, cnt = vr.validate_repository(self.root)
        self.assertEqual(errs, [])
        self.assertEqual(cnt, 1)

    def test_missing_paper_tex_or_pdf_fails(self) -> None:
        rdir = self._add_valid_report()
        (rdir / "paper" / "main.tex").unlink()
        errs, _ = vr.validate_repository(self.root)
        self.assertTrue(any("paper/main.tex" in e for e in errs))

    def test_summary_over_3_pages_fails(self) -> None:
        self._add_valid_report(with_summary=True, summary_pages=4)
        errs, _ = vr.validate_repository(self.root)
        self.assertTrue(any("1–3 pages" in e for e in errs))

    def test_review_missing_premise_basis_or_scores_fails(self) -> None:
        rdir = self._add_valid_report(with_review=True)
        (rdir / "review" / "REVIEW_SUMMARY.md").write_text("# Review\nNo premise or score.\n", encoding="utf-8")
        errs, _ = vr.validate_repository(self.root)
        self.assertTrue(any("Premise Basis" in e for e in errs))
        self.assertTrue(any("X / 8" in e for e in errs))

    def test_manifest_mismatch_fails(self) -> None:
        rdir = self._add_valid_report(with_manifest=True)
        (rdir / "paper" / "main.tex").write_text(
            "\\documentclass{article}\n\\begin{document}\nChanged.\n\\end{document}\n",
            encoding="utf-8",
        )
        errs, _ = vr.validate_repository(self.root)
        self.assertTrue(any("SHA-256 mismatch" in e for e in errs))

    def test_privacy_and_placeholder_guards(self) -> None:
        rdir = self._add_valid_report()
        (rdir / "paper" / "main.tex").write_text(
            "\\documentclass{article}\n\\begin{document}\n"
            "Path /Users/alice/secret and 10.10.1.2 and [CITATION NEEDED].\n"
            "\\end{document}\n",
            encoding="utf-8",
        )
        errs, _ = vr.validate_repository(self.root)
        self.assertTrue(any("host path" in e for e in errs))
        self.assertTrue(any("internal lab IP" in e for e in errs))
        self.assertTrue(any("CITATION_NEEDED" in e for e in errs))

    def test_catalog_sync_enforced(self) -> None:
        self._add_valid_report(register_catalog=False)
        errs, _ = vr.validate_repository(self.root)
        self.assertTrue(any("Research Catalog is missing" in e for e in errs))

    def test_lean_sorry_blocked_unless_wip(self) -> None:
        rdir = self._add_valid_report()
        (rdir / "lean").mkdir()
        (rdir / "lean" / "Main.lean").write_text("theorem t : True := by sorry\n", encoding="utf-8")
        errs, _ = vr.validate_repository(self.root)
        self.assertTrue(any("sorry" in e for e in errs))
        rm = rdir / "README.md"
        rm.write_text(rm.read_text(encoding="utf-8") + "\nStatus: WIP\n", encoding="utf-8")
        errs2, _ = vr.validate_repository(self.root)
        self.assertEqual(errs2, [])


if __name__ == "__main__":
    unittest.main()
