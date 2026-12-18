#!/usr/bin/env python3
"""Validate structure, PDFs, metadata, optional artifacts, Lean hygiene, and safety in reports/."""

from __future__ import annotations

import argparse
import codecs
import hashlib
import re
import shutil
import subprocess
import sys
from pathlib import Path

DEFAULT_ROOT = Path(__file__).resolve().parent.parent
DIR_NAME_RE = re.compile(r"^20\d\d-(0[1-9]|1[0-2])_[a-z0-9][a-z0-9_-]*$")

SECRET_PATTERNS = [
    ("private key header", re.compile(r"-----BEGIN [A-Z0-9 ]*PRIVATE KEY-----")),
    ("GitHub classic token", re.compile(r"\bghp_[A-Za-z0-9]{20,}\b")),
    ("GitHub fine-grained token", re.compile(r"\bgithub_pat_[A-Za-z0-9_]{20,}\b")),
    ("GitHub OAuth token", re.compile(r"\bgho_[A-Za-z0-9]{20,}\b")),
    ("AWS access key", re.compile(r"\bAKIA[0-9A-Z]{16}\b")),
    ("internal lab IP (10.10.x.x)", re.compile(r"\b10\.10\.\d{1,3}\.\d{1,3}\b")),
]

HOST_PATH_PATTERNS = [
    ("macOS host path", re.compile(r"/Users/[^/\s\"'<>`]+/")),
    ("Linux home path", re.compile(r"/home/[^/\s\"'<>`]+/")),
    ("Windows host path", re.compile(r"[A-Za-z]:\\Users\\[^\\\s\"'<>`]+\\")),
]

PLACEHOLDER_ALL_PATTERNS = [
    ("CITATION_NEEDED placeholder", re.compile(r"\[CITATION\s+NEEDED\]", re.IGNORECASE)),
    ("TBD placeholder", re.compile(r"\[TBD\]", re.IGNORECASE)),
]
TODO_RE = re.compile(r"\bTODO\b")

FORBIDDEN_ARTIFACT_SUFFIXES = {
    ".aux", ".log", ".out", ".fls", ".fdb_latexmk", ".synctex.gz",
    ".bbl", ".blg", ".toc", ".nav", ".snm",
}
FORBIDDEN_ARTIFACT_NAMES = {
    ".DS_Store", ".main.build.json", ".summary.build.json",
}
FORBIDDEN_ARTIFACT_DIRS = {".lake", "__pycache__"}

BINARY_SKIP_SUFFIXES = {
    ".pdf", ".png", ".jpg", ".jpeg", ".gif", ".webp", ".bmp", ".ico", ".tiff", ".tif",
    ".zip", ".gz", ".tar", ".bz2", ".xz", ".7z", ".rar",
    ".bin", ".o", ".a", ".so", ".dylib", ".dll", ".exe", ".pyc", ".pyo", ".wasm",
    ".ttf", ".otf", ".woff", ".woff2", ".eot", ".mp3", ".mp4", ".wav", ".mov",
    ".hdf5", ".h5", ".npz", ".npy", ".pkl", ".parquet", ".sqlite", ".db",
}

REQUIRED_STANDARD_DOCS = (
    "standards/EVALUATION_RUBRIC.md",
    "standards/JOURNAL_BENCHMARKS.md",
    "standards/REPORT_SPEC.md",
    "template/README.md",
)


def is_utf8_text_file(path: Path) -> bool:
    if not path.is_file() or path.is_symlink():
        return False
    if path.suffix.lower() in BINARY_SKIP_SUFFIXES:
        return False
    decoder = codecs.getincrementaldecoder("utf-8")(errors="strict")
    with path.open("rb") as f:
        while True:
            chunk = f.read(65536)
            if not chunk:
                break
            if b"\x00" in chunk:
                return False
            try:
                decoder.decode(chunk, final=False)
            except UnicodeDecodeError:
                return False
    try:
        decoder.decode(b"", final=True)
    except UnicodeDecodeError:
        return False
    return True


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


def strip_tex_line_comment(line: str) -> str:
    return re.sub(r"(?<!\\)((?:\\\\)*)%.*$", r"\1", line)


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


def count_pdf_pages(pdf_path: Path) -> int | None:
    if not pdf_path.is_file() or pdf_path.is_symlink():
        return None
    raw_head = pdf_path.read_bytes()[:16]
    if not raw_head.startswith(b"%PDF-"):
        return None
    pdfinfo = shutil.which("pdfinfo")
    if pdfinfo:
        r = subprocess.run([pdfinfo, str(pdf_path)], capture_output=True, text=True, timeout=15)
        if r.returncode != 0:
            return None
        m = re.search(r"^Pages:\s+(\d+)", r.stdout, re.MULTILINE)
        return int(m.group(1)) if m else None
    raw = pdf_path.read_bytes()
    counts = [int(x) for x in re.findall(rb"/Type\s*/Pages\b[^>]*?/Count\s+(\d+)", raw)]
    if counts:
        return max(counts)
    pages = len(re.findall(rb"/Type\s*/Page\b(?!s)", raw))
    return pages or None


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _tex_ref_is_unsafe(raw_arg: str) -> bool:
    for item in raw_arg.split(","):
        p = item.strip().strip('"').strip("'")
        if not p:
            continue
        if p.startswith("/") or p.startswith("~/") or p.startswith("\\"):
            return True
        if ".." in re.split(r"[/\\]+", p):
            return True
    return False


def validate_tex_file(tex_path: Path, rel_display: str) -> list[str]:
    errs: list[str] = []
    if not is_utf8_text_file(tex_path):
        return [f"{rel_display}: must be a valid UTF-8 text file"]
    text = tex_path.read_text(encoding="utf-8")
    if not text.strip():
        return [f"{rel_display}: LaTeX source file is empty"]
    clean_lines: list[str] = []
    for lineno, ln in enumerate(text.splitlines(), 1):
        code = strip_tex_line_comment(ln)
        clean_lines.append(code)
        if re.search(r"\\write18\b", code):
            errs.append(f"{rel_display}:{lineno}: forbidden \\write18 directive")
    stripped = "\n".join(clean_lines)
    braced_ref = re.compile(
        r"\\(?:input|include|includeonly|includegraphics|bibliography|addbibresource|subfile|"
        r"lstinputlisting|verbatiminput|InputIfFileExists|import|subimport)\s*(?:\[[^\]]*\]\s*)*\{([^}]*)\}",
        re.DOTALL,
    )
    for m in braced_ref.finditer(stripped):
        if _tex_ref_is_unsafe(m.group(1)):
            errs.append(f"{rel_display}: unsafe absolute or parent path in TeX reference ({m.group(1).strip()})")
    bare_input = re.compile(r"\\input\s+([^\s{][^\s]*)")
    for m in bare_input.finditer(stripped):
        if _tex_ref_is_unsafe(m.group(1)):
            errs.append(f"{rel_display}: unsafe absolute or parent path in \\input ({m.group(1).strip()})")
    return errs


def validate_review_summary(review_path: Path, rel_display: str) -> list[str]:
    errs: list[str] = []
    if not is_utf8_text_file(review_path):
        return [f"{rel_display}: must be a valid UTF-8 Markdown file"]
    md = review_path.read_text(encoding="utf-8")
    if not md.strip():
        return [f"{rel_display}: review summary is empty"]
    m_premise = re.search(r"Premise\s+Basis\*{0,2}\s*:\*{0,2}\s*(.+)", md, re.IGNORECASE)
    if not m_premise or not m_premise.group(1).strip().strip("`*"):
        errs.append(
            f"{rel_display}: missing explicit `Premise Basis:` declaration "
            "(state `None` or the exact cited OpenAI public theorem(s))"
        )
    # Require at least one valid reviewer score in [0, 8] (single-track X / 8 or X/8)
    valid_scores = 0
    for ln in md.splitlines():
        if "|" not in ln:
            continue
        if re.search(r"^\s*\|?\s*:?-{2,}:?\s*\|", ln):
            continue
        m_sc = re.search(r"(?<![\d.\-])(\d+(?:\.\d+)?)\s*/\s*8(?![\d.])", re.sub(r"[*`]", "", ln))
        if m_sc:
            val = float(m_sc.group(1))
            if 0.0 <= val <= 8.0:
                valid_scores += 1
    if valid_scores == 0:
        errs.append(f"{rel_display}: must include at least one valid `X / 8` reviewer score row")
    return errs


def validate_manifest(report_dir: Path, manifest_path: Path, rel_display: str) -> list[str]:
    errs: list[str] = []
    if not is_utf8_text_file(manifest_path):
        return [f"{rel_display}: must be valid UTF-8"]
    text = manifest_path.read_text(encoding="utf-8")
    if not text or not text.endswith("\n"):
        return [f"{rel_display}: manifest must be non-empty and end with a newline"]
    listed: dict[str, str] = {}
    for lineno, ln in enumerate(text.splitlines(), 1):
        m = re.fullmatch(r"([0-9a-f]{64})  (.+)", ln)
        if not m:
            errs.append(f"{rel_display}:{lineno}: malformed SHA-256 manifest line")
            continue
        dig, rel = m.group(1), m.group(2)
        if rel in listed:
            errs.append(f"{rel_display}:{lineno}: duplicate manifest path `{rel}`")
            continue
        if rel.startswith("/") or ".." in rel.split("/"):
            errs.append(f"{rel_display}:{lineno}: unsafe path `{rel}`")
            continue
        listed[rel] = dig

    actual: dict[str, str] = {}
    for p in sorted(report_dir.rglob("*")):
        if not p.is_file() or p.is_symlink():
            continue
        rel = p.relative_to(report_dir).as_posix()
        if rel == "MANIFEST.sha256" or p.name == ".gitkeep":
            continue
        if any(part in FORBIDDEN_ARTIFACT_DIRS for part in p.relative_to(report_dir).parts):
            continue
        actual[rel] = sha256_file(p)

    for rel, expected_dig in sorted(listed.items()):
        if rel not in actual:
            errs.append(f"{rel_display}: listed file missing: `{rel}`")
        elif actual[rel] != expected_dig:
            errs.append(f"{rel_display}: SHA-256 mismatch for `{rel}`")
    for rel in sorted(set(actual) - set(listed)):
        errs.append(f"{rel_display}: file present in report directory but missing from manifest: `{rel}`")
    return errs


def validate_report(report_dir: Path, root: Path) -> list[str]:
    errs: list[str] = []
    name = report_dir.name
    if not DIR_NAME_RE.match(name):
        errs.append(
            f"{name}: directory name must match YYYY-MM_<short-slug> "
            "(lowercase alphanumeric, `_`, `-`)"
        )

    # 1. Required README.md
    readme = report_dir / "README.md"
    is_wip = False
    if not readme.is_file() or readme.is_symlink():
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
        ai_body = section_body(md, "AI-Assistance Disclosure")
        if not ai_body:
            errs.append(
                f"{name}/README.md: must contain a non-empty `## AI-Assistance Disclosure` section"
            )

    # 2. Required paper/main.pdf and paper/main.tex
    paper_dir = report_dir / "paper"
    paper_pdf = paper_dir / "main.pdf"
    paper_tex = paper_dir / "main.tex"
    if not paper_dir.is_dir() or paper_dir.is_symlink():
        errs.append(f"{name}: missing required `paper/` directory")
    else:
        if not paper_pdf.is_file() or paper_pdf.is_symlink():
            errs.append(f"{name}: missing required `paper/main.pdf`")
        else:
            p_pages = count_pdf_pages(paper_pdf)
            if p_pages is None or p_pages < 1:
                errs.append(f"{name}/paper/main.pdf: invalid or unreadable PDF")
        if not paper_tex.is_file() or paper_tex.is_symlink():
            errs.append(f"{name}: missing required `paper/main.tex`")
        else:
            errs.extend(validate_tex_file(paper_tex, f"{name}/paper/main.tex"))
        for extra_tex in sorted(paper_dir.rglob("*.tex")):
            if extra_tex == paper_tex:
                continue
            errs.extend(validate_tex_file(extra_tex, extra_tex.relative_to(root).as_posix()))

    # 3. Optional / recommended summary/ (strictly validated if present)
    summary_dir = report_dir / "summary"
    if summary_dir.is_dir():
        summary_files = [p for p in summary_dir.rglob("*") if p.is_file() and p.name != ".gitkeep"]
        if summary_files:
            sum_pdf = summary_dir / "summary.pdf"
            sum_tex = summary_dir / "summary.tex"
            if not sum_pdf.is_file() or sum_pdf.is_symlink():
                errs.append(f"{name}/summary/: directory present without `summary.pdf`")
            else:
                s_pages = count_pdf_pages(sum_pdf)
                if s_pages is None:
                    errs.append(f"{name}/summary/summary.pdf: invalid or unreadable PDF")
                elif not (1 <= s_pages <= 3):
                    errs.append(
                        f"{name}/summary/summary.pdf: executive summary must be 1–3 pages (found {s_pages})"
                    )
            if sum_tex.is_file():
                errs.extend(validate_tex_file(sum_tex, f"{name}/summary/summary.tex"))

    # 4. Optional / recommended review/REVIEW_SUMMARY.md (strictly validated if present)
    review_dir = report_dir / "review"
    if review_dir.is_dir():
        review_files = [p for p in review_dir.rglob("*") if p.is_file() and p.name != ".gitkeep"]
        if review_files:
            rev_md = review_dir / "REVIEW_SUMMARY.md"
            if not rev_md.is_file() or rev_md.is_symlink():
                errs.append(f"{name}/review/: directory present without `REVIEW_SUMMARY.md`")
            else:
                errs.extend(validate_review_summary(rev_md, f"{name}/review/REVIEW_SUMMARY.md"))

    # 5. Optional Lean 4 checks (0 sorry/admit unless Status: WIP)
    if not is_wip:
        for lean_file in sorted(report_dir.rglob("*.lean")):
            if ".lake" in lean_file.parts:
                continue
            raw = lean_file.read_text(encoding="utf-8", errors="replace")
            cleaned = strip_lean_comments(raw)
            for kw in ("sorry", "admit"):
                if re.search(rf"\b{kw}\b", cleaned):
                    rel = lean_file.relative_to(root)
                    errs.append(
                        f"{rel}: contains `{kw}` (add `Status: WIP` in README.md if incomplete)"
                    )

    # 6. Optional MANIFEST.sha256 verification
    manifest_path = report_dir / "MANIFEST.sha256"
    if manifest_path.is_file():
        errs.extend(validate_manifest(report_dir, manifest_path, f"{name}/MANIFEST.sha256"))

    # 7. Hygiene, secret, host-path, internal-leak, and placeholder checks across all files
    for path in sorted(report_dir.rglob("*")):
        rel_in_report = path.relative_to(report_dir)
        rel_display = path.relative_to(root).as_posix()
        if path.is_symlink():
            errs.append(f"{rel_display}: symlinks are forbidden inside reports/")
            continue
        if path.is_dir():
            if path.name in FORBIDDEN_ARTIFACT_DIRS:
                errs.append(f"{rel_display}: forbidden build/cache directory `{path.name}`")
            continue
        if any(part in FORBIDDEN_ARTIFACT_DIRS for part in rel_in_report.parts):
            continue
        if path.name in FORBIDDEN_ARTIFACT_NAMES or any(
            path.name.lower().endswith(sfx) for sfx in FORBIDDEN_ARTIFACT_SUFFIXES
        ):
            errs.append(f"{rel_display}: forbidden temporary/build artifact committed")
            continue
        if not is_utf8_text_file(path):
            continue
        text = path.read_text(encoding="utf-8")
        for label, pat in SECRET_PATTERNS:
            if pat.search(text):
                errs.append(f"{rel_display}: matched forbidden secret pattern ({label})")
        for label, pat in HOST_PATH_PATTERNS:
            if pat.search(text):
                errs.append(f"{rel_display}: matched forbidden host path ({label})")
        is_tex = path.suffix.lower() in (".tex", ".bib")
        is_md = path.suffix.lower() == ".md"
        for lineno, line in enumerate(text.splitlines(), 1):
            scan_line = strip_tex_line_comment(line) if is_tex else line
            for label, pat in PLACEHOLDER_ALL_PATTERNS:
                if pat.search(scan_line):
                    errs.append(f"{rel_display}:{lineno}: unresolved {label}")
            if (is_tex or is_md) and TODO_RE.search(scan_line):
                errs.append(f"{rel_display}:{lineno}: unresolved TODO marker")

    return errs


def validate_repo_docs_and_catalog(root: Path, report_dirs: list[Path]) -> list[str]:
    errs: list[str] = []
    for rel in REQUIRED_STANDARD_DOCS:
        fp = root / rel
        if not fp.is_file():
            errs.append(f"missing required standard/template document: `{rel}`")
            continue
        text = fp.read_text(encoding="utf-8", errors="replace")
        for label, pat in SECRET_PATTERNS:
            if pat.search(text):
                errs.append(f"{rel}: matched forbidden secret pattern ({label})")
        for label, pat in HOST_PATH_PATTERNS:
            # Skip spec/contributor docs that intentionally illustrate forbidden path examples
            if rel in ("standards/REPORT_SPEC.md", "CONTRIBUTING.md"):
                continue
            if pat.search(text):
                errs.append(f"{rel}: matched forbidden host path ({label})")

    root_readme = root / "README.md"
    if not root_readme.is_file():
        errs.append("missing root README.md")
        return errs
    root_md = root_readme.read_text(encoding="utf-8", errors="replace")
    existing_names = {d.name for d in report_dirs}

    for name in sorted(existing_names):
        if f"reports/{name}" not in root_md:
            errs.append(
                f"README.md: Research Catalog is missing an entry linking to `reports/{name}/`"
            )

    for m in re.finditer(r"reports/(20\d\d-(?:0[1-9]|1[0-2])_[a-z0-9][a-z0-9_-]*)", root_md):
        linked = m.group(1)
        if linked not in existing_names:
            errs.append(
                f"README.md: broken catalog link to non-existent report `reports/{linked}/`"
            )
    return errs


def validate_repository(root: Path) -> tuple[list[str], int]:
    reports_dir = root / "reports"
    if not reports_dir.is_dir():
        return ["missing reports/ directory"], 0

    entries = sorted(p for p in reports_dir.iterdir() if not p.name.startswith("."))
    bad_files = [p for p in entries if not p.is_dir()]
    report_dirs = [p for p in entries if p.is_dir()]

    all_errors: list[str] = []
    for f in bad_files:
        all_errors.append(
            f"reports/{f.name}: unexpected file directly inside reports/ (put reports in subdirectories)"
        )
    for rdir in report_dirs:
        all_errors.extend(validate_report(rdir, root))
    all_errors.extend(validate_repo_docs_and_catalog(root, report_dirs))
    return all_errors, len(report_dirs)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--root",
        type=Path,
        default=DEFAULT_ROOT,
        help="Repository root directory to validate (defaults to repo containing this script).",
    )
    args = parser.parse_args(argv)
    all_errors, count = validate_repository(args.root.resolve())
    if all_errors:
        print(f"VALIDATION FAILED ({len(all_errors)} issue(s)):", file=sys.stderr)
        for err in all_errors:
            print(f"  - {err}", file=sys.stderr)
        return 1
    print(f"VALIDATION PASSED ({count} report(s) checked).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
