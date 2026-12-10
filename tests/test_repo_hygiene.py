"""Repository-wide hygiene tests: syntax (Python/Bash/R), zero hardcoded host paths, and R parity."""

from __future__ import annotations

import py_compile
import re
import shutil
import subprocess
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]

FORBIDDEN_PATTERNS = re.compile(
    r"(/home/james|/mnt/572cde9a|/work/schnablelab|/work/jyanglab|/home/schnablelab"
    r"|/lustre/work|/util/opt|/opt/anaconda|jschnable|waqarali|swan\.unl"
    r"|panicle_followup/lib|SorghumHotspots)"
)
CODE_SUFFIXES = {".py", ".R", ".sh", ".sbatch", ".slurm", ".cpp"}


def _iter_repo_files(suffixes: set[str]) -> list[Path]:
    out = []
    for p in sorted(REPO_ROOT.rglob("*")):
        if not p.is_file() or p.suffix not in suffixes:
            continue
        if any(part.startswith(".") or part == "__pycache__" for part in p.relative_to(REPO_ROOT).parts):
            continue
        out.append(p)
    return out


def test_zero_hardcoded_host_paths() -> None:
    hits = []
    for p in _iter_repo_files(CODE_SUFFIXES):
        if p.resolve() == Path(__file__).resolve():
            continue
        for lineno, line in enumerate(p.read_text(errors="ignore").splitlines(), start=1):
            if FORBIDDEN_PATTERNS.search(line):
                hits.append(f"{p.relative_to(REPO_ROOT)}:{lineno}: {line.strip()}")
    assert not hits, "Hardcoded host/user paths found:\n" + "\n".join(hits)


def test_all_python_files_compile() -> None:
    errs = []
    for p in _iter_repo_files({".py"}):
        try:
            py_compile.compile(str(p), doraise=True)
        except py_compile.PyCompileError as exc:
            errs.append(f"{p.relative_to(REPO_ROOT)}: {exc}")
    assert not errs, "Python syntax errors:\n" + "\n".join(errs)


def test_all_shell_scripts_parse() -> None:
    errs = []
    for p in _iter_repo_files({".sh", ".sbatch", ".slurm"}):
        res = subprocess.run(["bash", "-n", str(p)], capture_output=True, text=True)
        if res.returncode != 0:
            errs.append(f"{p.relative_to(REPO_ROOT)}: {res.stderr.strip()}")
    assert not errs, "Shell syntax errors:\n" + "\n".join(errs)


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript not available")
def test_all_r_files_parse() -> None:
    r_files = _iter_repo_files({".R"})
    errs = []
    for p in r_files:
        res = subprocess.run(
            ["Rscript", "-e", f'parse(file="{p}")'],
            capture_output=True,
            text=True,
        )
        if res.returncode != 0:
            errs.append(f"{p.relative_to(REPO_ROOT)}: {res.stderr.strip()}")
    assert not errs, "R parse errors:\n" + "\n".join(errs)


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript not available")
def test_skato_modea_synthetic_parity() -> None:
    res = subprocess.run(
        ["Rscript", str(REPO_ROOT / "tests" / "test_skato_parity.R")],
        capture_output=True,
        text=True,
    )
    assert res.returncode == 0, f"SKAT-O parity test failed:\n{res.stdout}\n{res.stderr}"


def test_no_oversized_tracked_files() -> None:
    """Enforce the < 10 MB single-file cap for tracked repository files (see AGENTS.md)."""
    max_bytes = 10 * 1024 * 1024
    res = subprocess.run(
        ["git", "-C", str(REPO_ROOT), "ls-files", "-z"],
        capture_output=True,
        check=True,
    )
    oversized = []
    for rel in res.stdout.decode("utf-8", errors="ignore").split("\0"):
        if not rel:
            continue
        p = REPO_ROOT / rel
        if p.is_file() and p.stat().st_size > max_bytes:
            oversized.append(f"{rel} ({p.stat().st_size / 1024 / 1024:.2f} MB)")
    assert not oversized, "Tracked files exceed 10 MB cap:\n" + "\n".join(oversized)
