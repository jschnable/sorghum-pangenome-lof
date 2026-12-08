"""Unit tests for centralized path & dataset-layout resolution (paths.py & paths.R)."""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]


def _run_py_paths(env_extra: dict[str, str], expr: str) -> str:
    env = {k: v for k, v in os.environ.items() if not k.startswith("SORGHUM_")}
    env.update(env_extra)
    out = subprocess.check_output(
        [sys.executable, "-c", f"import sys; sys.path.insert(0, {str(REPO_ROOT)!r}); import paths; print({expr})"],
        env=env,
        text=True,
    )
    return out.strip()


def test_workspace_layout_default(tmp_path: Path) -> None:
    res = _run_py_paths(
        {"SORGHUM_DATA_DIR": str(tmp_path), "SORGHUM_DATA_LAYOUT": "workspace"},
        "(paths.DATA_LAYOUT, str(paths.data_path('v5_downstream', 'x.tsv')), str(paths.dataset_path('downstream', 'x.tsv')))",
    )
    layout, p1, p2 = eval(res)
    assert layout == "workspace"
    assert p1 == str(tmp_path / "v5_downstream" / "x.tsv")
    assert p2 == p1


def test_canonical_layout_translation(tmp_path: Path) -> None:
    res = _run_py_paths(
        {"SORGHUM_DATA_DIR": str(tmp_path), "SORGHUM_DATA_LAYOUT": "canonical"},
        "(paths.DATA_LAYOUT, str(paths.data_path('v5_downstream', 'a', 'b.tsv')), str(paths.data_path('rv_clean_20261207/inputs/x.tsv')))",
    )
    layout, p1, p2 = eval(res)
    assert layout == "canonical"
    assert p1 == str(tmp_path / "04_downstream" / "a" / "b.tsv")
    assert p2 == str(tmp_path / "05_skato_btxscan" / "inputs" / "x.tsv")


def test_auto_layout_detects_canonical(tmp_path: Path) -> None:
    (tmp_path / "04_downstream").mkdir()
    res = _run_py_paths(
        {"SORGHUM_DATA_DIR": str(tmp_path)},
        "(paths.DATA_LAYOUT, str(paths.data_path('gwas_panicle_lab_v24_20261114', 'pheno.tsv')))",
    )
    layout, p1 = eval(res)
    assert layout == "canonical"
    assert p1 == str(tmp_path / "01_gwas_lab" / "pheno.tsv")


def test_per_dataset_env_override(tmp_path: Path) -> None:
    custom = tmp_path / "custom_skato"
    res = _run_py_paths(
        {"SORGHUM_DATA_DIR": str(tmp_path), "SORGHUM_SKATO_DIR": str(custom)},
        "str(paths.data_path('rv_clean_20261207', 'inputs', 'k.tsv'))",
    )
    assert res == str(custom / "inputs" / "k.tsv")


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript not available")
def test_paths_r_layout_parity(tmp_path: Path) -> None:
    env = {k: v for k, v in os.environ.items() if not k.startswith("SORGHUM_")}
    env["SORGHUM_DATA_DIR"] = str(tmp_path)
    env["SORGHUM_DATA_LAYOUT"] = "canonical"
    code = (
        f'source("{REPO_ROOT / "paths.R"}"); '
        'cat(SORGHUM_DATA_LAYOUT, "\\n", '
        'sorghum_data_path("rv_clean_20261207", "inputs", "k.tsv"), "\\n", '
        'sorghum_data_path("v5_downstream/a/b.tsv"), "\\n", sep="")'
    )
    lines = subprocess.check_output(["Rscript", "-e", code], env=env, text=True).strip().splitlines()
    assert lines[0] == "canonical"
    assert lines[1] == str(tmp_path / "05_skato_btxscan" / "inputs" / "k.tsv")
    assert lines[2] == str(tmp_path / "04_downstream" / "a" / "b.tsv")
