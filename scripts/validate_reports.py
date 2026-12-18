#!/usr/bin/env python3
"""Validate structure, metadata, Lean hygiene, and secret safety in reports/."""

from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REPORTS_DIR = ROOT / "reports"
DIR_NAME_RE = re.compile(r"^20\d\d-(0[1-9]|1[0-2])_[a-z0-9][a-z0-9_-]*$")

SECRET_PATTERNS = [
    ("private key header", re.compile(r"-----BEGIN [A-Z0-9 ]*PRIVATE KEY-----")),
    ("GitHub classic token", re.compile(r"\bghp_[A-Za-z0-9]{20,}\b")),
    ("GitHub fine-grained token", re.compile(r"\bgithub_pat_[A-Za-z0-9_]{20,}\b")),
    ("internal lab IP (10.10.x.x)", re.compile(r"\b10\.10\.\d{1,3}\.\d{1,3}\b")),
]

TEXT_SUFFIXES = {
    ".md", ".txt", ".tex", ".bib", ".lean", ".toml", ".py", ".sh",
    ".yml", ".yaml", ".json", ".csv", ".cpp", ".hpp", ".c", ".h", ".cu",
}


def strip_lean_comments(src: str) -> str:
    """Remove Lean 4 line (`-- ...`) and nested block (`/- ... -/`) comments."""
    out: list[str] = []
    i = 0
    n = len(src)
    block_depth = 0
    while i < n:
        if block_depth == 0 and src.startswith("--", i):
            nl = src.find("\n", i)
            if nl == -1:
                break
            out.append("\n")
            i = nl + 1
        elif src.startswith("/-", i):
            block_depth += 1
            i += 2
        elif block_depth > 0 and src.startswith("-/", i):
            block_depth -= 1
            i += 2
        else:
            if block_depth == 0:
                out.append(src[i])
            elif src[i] == "\n":
                out.append("\n")
            i += 1
    return "".join(out)


def section_body(md: str, heading: str) -> str | None:
    m = re.search(rf"^##\s+.*{re.escape(heading)}.*$", md, re.IGNORECASE | re.MULTILINE)
    if not m:
        return None
    start = m.end()
    nxt = re.search(r"^##\s+", md[start:], re.MULTILINE)
    end = start + nxt.start() if nxt else len(md)
    body = md[start:end].strip()
    body_no_hr = re.sub(r"^---+\s*$", "", body, flags=re.MULTILINE).strip()
    return body_no_hr


def validate_report(report_dir: Path) -> list[str]:
    errs: list[str] = []
    name = report_dir.name
    if not DIR_NAME_RE.match(name):
        errs.append(
            f"{name}: directory name must match YYYY-MM_<short-slug> "
            "(lowercase alphanumeric, `_`, `-`)"
        )

    readme = report_dir / "README.md"
    is_wip = False
    if not readme.is_file():
        errs.append(f"{name}: missing required README.md")
    else:
        md = readme.read_text(encoding="utf-8", errors="replace")
        is_wip = bool(re.search(r"Status\s*:\s*WIP\b", md, re.IGNORECASE))
        if not re.search(r"\bAuthors?\b", md, re.IGNORECASE):
            errs.append(f"{name}/README.md: missing Authors metadata")
        abs_body = section_body(md, "Abstract")
        res_body = section_body(md, "Main Results")
        if not abs_body and not res_body:
            errs.append(
                f"{name}/README.md: must contain a non-empty `## Abstract` or `## Main Results` section"
            )
        ver_body = section_body(md, "Verification")
        if not ver_body:
            errs.append(
                f"{name}/README.md: must contain a non-empty `## Verification` section"
            )

    if not is_wip:
        for lean_file in sorted(report_dir.rglob("*.lean")):
            if ".lake" in lean_file.parts:
                continue
            raw = lean_file.read_text(encoding="utf-8", errors="replace")
            cleaned = strip_lean_comments(raw)
            for kw in ("sorry", "admit"):
                if re.search(rf"\b{kw}\b", cleaned):
                    rel = lean_file.relative_to(ROOT)
                    errs.append(
                        f"{rel}: contains `{kw}` (add `Status: WIP` in README.md if incomplete)"
                    )

    for path in sorted(report_dir.rglob("*")):
        if not path.is_file() or ".lake" in path.parts:
            continue
        if path.suffix.lower() not in TEXT_SUFFIXES and path.name not in {"Makefile", "Dockerfile"}:
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        for label, pat in SECRET_PATTERNS:
            if pat.search(text):
                rel = path.relative_to(ROOT)
                errs.append(f"{rel}: matched forbidden pattern ({label})")

    return errs


def main() -> int:
    if not REPORTS_DIR.is_dir():
        print("ERROR: missing reports/ directory", file=sys.stderr)
        return 1

    entries = sorted(
        p for p in REPORTS_DIR.iterdir()
        if not p.name.startswith(".")
    )
    bad_files = [p for p in entries if not p.is_dir()]
    report_dirs = [p for p in entries if p.is_dir()]

    all_errors: list[str] = []
    for f in bad_files:
        all_errors.append(f"reports/{f.name}: unexpected file directly inside reports/ (put reports in subdirectories)")

    for rdir in report_dirs:
        all_errors.extend(validate_report(rdir))

    if all_errors:
        print(f"VALIDATION FAILED ({len(all_errors)} issue(s)):", file=sys.stderr)
        for err in all_errors:
            print(f"  - {err}", file=sys.stderr)
        return 1

    print(f"VALIDATION PASSED ({len(report_dirs)} report(s) checked).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
