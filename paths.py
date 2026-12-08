"""Centralized path, dataset-layout, and environment configuration for sorghum-pangenome-lof.

Every analysis, validation, figure, and table script in this repository resolves
data, reference, HPC, and output locations through this module rather than
hardcoded workstation or cluster paths.

Dataset layouts (controlled by ``SORGHUM_DATA_LAYOUT``):
  - ``auto`` (default): uses ``canonical`` if ``<SORGHUM_DATA_DIR>/04_downstream`` exists
    and ``<SORGHUM_DATA_DIR>/v5_downstream`` does not; otherwise ``workspace``.
  - ``workspace``: historical dated project folder names (e.g., ``v5_downstream``,
    ``gwas_panicle_lab_v24_20261114``, ``rv_clean_20261207``).
  - ``canonical``: clean, undated Zenodo-bundle folder names (e.g., ``04_downstream``,
    ``01_gwas_lab``, ``05_skato_btxscan``).

Any individual dataset directory can also be overridden directly via its
``SORGHUM_<DATASET>_DIR`` environment variable (see ``config.env.example``).
"""

from __future__ import annotations

import os
import sys
import tempfile
from pathlib import Path

REPO_ROOT: Path = Path(__file__).resolve().parent
DOWNSTREAM_LIB: Path = REPO_ROOT / "04_downstream_and_figures" / "lib"


def _env_path(name: str, default: Path) -> Path:
    val = os.environ.get(name, "").strip()
    return Path(val).expanduser() if val else default


DATA_DIR: Path = _env_path("SORGHUM_DATA_DIR", REPO_ROOT / "data")
COMMON_DATA_DIR: Path = _env_path("SORGHUM_COMMON_DATA_DIR", DATA_DIR / "Common_Data")
OUT_DIR: Path = _env_path("SORGHUM_OUT_DIR", DATA_DIR / "outputs")
FIGURES_DIR: Path = _env_path("SORGHUM_FIGURES_DIR", OUT_DIR / "figures")
TABLES_DIR: Path = _env_path("SORGHUM_TABLES_DIR", OUT_DIR / "tables")
HPC_DIR: Path = _env_path("SORGHUM_HPC_DIR", DATA_DIR / "hpc")
PANGENOME_DIR: Path = _env_path("SORGHUM_PANGENOME_DIR", COMMON_DATA_DIR / "SorghumPanGenome")
TMP_DIR: Path = _env_path("SORGHUM_TMP_DIR", Path(tempfile.gettempdir()))


# Logical dataset directory mapping: workspace (historical) <-> canonical (clean Zenodo layout)
DATASET_LAYOUTS: dict[str, dict[str, str]] = {
    "blues":       {"workspace": "blues_v24",                      "canonical": "01_blues",             "env": "SORGHUM_BLUES_DIR"},
    "blues_v23":   {"workspace": "blues_v23",                      "canonical": "01_blues_prev",        "env": "SORGHUM_BLUES_PREV_DIR"},
    "gwas_lab":    {"workspace": "gwas_panicle_lab_v24_20261114",  "canonical": "01_gwas_lab",          "env": "SORGHUM_GWAS_LAB_DIR"},
    "gwas_37":     {"workspace": "gwas_panicle_v24_20261114",      "canonical": "01_gwas_37traits",     "env": "SORGHUM_GWAS_37_DIR"},
    "kmer_v5":     {"workspace": "kmer_gwas_v5_20261116",          "canonical": "01_kmer_gwas",         "env": "SORGHUM_KMER_V5_DIR"},
    "kmer_v4":     {"workspace": "kmer_v4_build",                  "canonical": "01_kmer_gwas_prev",    "env": "SORGHUM_KMER_V4_DIR"},
    "ancestral":   {"workspace": "comparative_v6",                 "canonical": "02_ancestral_models",  "env": "SORGHUM_ANCESTRAL_DIR"},
    "lof_census":  {"workspace": "lof_census_v6B",                 "canonical": "03_lof_census",        "env": "SORGHUM_LOF_CENSUS_DIR"},
    "lof_calls":   {"workspace": "v4_lof_calls",                   "canonical": "04_curated_lof_calls", "env": "SORGHUM_LOF_CALLS_DIR"},
    "downstream":  {"workspace": "v5_downstream",                  "canonical": "04_downstream",        "env": "SORGHUM_DOWNSTREAM_DIR"},
    "paper_figs":  {"workspace": "paper_figures",                  "canonical": "04_figure_inputs",     "env": "SORGHUM_PAPER_FIGS_DIR"},
    "skato":       {"workspace": "rv_clean_20261207",              "canonical": "05_skato_btxscan",     "env": "SORGHUM_SKATO_DIR"},
    "skato_prev":  {"workspace": "rv_rebuild_20261103",            "canonical": "05_skato_prev",        "env": "SORGHUM_SKATO_PREV_DIR"},
    "skato_rerun": {"workspace": "rv_rerun_v24_20261114",          "canonical": "05_skato_rerun",       "env": "SORGHUM_SKATO_RERUN_DIR"},
    "ma1":         {"workspace": "ma1_checks_20261103",            "canonical": "05_ma1_alleles",       "env": "SORGHUM_MA1_DIR"},
}


def _detect_layout() -> str:
    raw = os.environ.get("SORGHUM_DATA_LAYOUT", "auto").strip().lower()
    if raw in ("workspace", "canonical"):
        return raw
    if raw not in ("", "auto"):
        raise ValueError(f"Invalid SORGHUM_DATA_LAYOUT={raw!r}; expected 'auto', 'workspace', or 'canonical'")
    if (DATA_DIR / "04_downstream").exists() and not (DATA_DIR / "v5_downstream").exists():
        return "canonical"
    return "workspace"


DATA_LAYOUT: str = _detect_layout()

# Reverse lookup from any workspace/canonical directory name or logical key -> logical key
_ALIAS_TO_KEY: dict[str, str] = {}
for _key, _spec in DATASET_LAYOUTS.items():
    _ALIAS_TO_KEY[_key] = _key
    _ALIAS_TO_KEY[_spec["workspace"]] = _key
    _ALIAS_TO_KEY[_spec["canonical"]] = _key


def dataset_dir(key: str) -> Path:
    """Resolve a logical dataset root directory using env override or active DATA_LAYOUT."""
    spec = DATASET_LAYOUTS[key]
    override = os.environ.get(spec["env"], "").strip()
    if override:
        return Path(override).expanduser()
    return DATA_DIR / spec[DATA_LAYOUT]


def dataset_path(key: str, *parts: str | os.PathLike[str]) -> Path:
    """Join subpaths beneath a logical dataset root."""
    return dataset_dir(key).joinpath(*parts)


# Clean logical dataset directory constants
BLUES_DIR: Path = dataset_dir("blues")
GWAS_LAB_DIR: Path = dataset_dir("gwas_lab")
GWAS_37_DIR: Path = dataset_dir("gwas_37")
KMER_V5_DIR: Path = dataset_dir("kmer_v5")
KMER_V4_DIR: Path = dataset_dir("kmer_v4")
ANCESTRAL_DIR: Path = dataset_dir("ancestral")
LOF_CENSUS_DIR: Path = dataset_dir("lof_census")
LOF_CALLS_DIR: Path = dataset_dir("lof_calls")
DOWNSTREAM_DIR: Path = dataset_dir("downstream")
PAPER_FIGS_DIR: Path = dataset_dir("paper_figs")
SKATO_DIR: Path = dataset_dir("skato")
MA1_DIR: Path = dataset_dir("ma1")

# Frequently referenced shared datasets & annotation files
VCF_916: Path = _env_path(
    "SORGHUM_VCF",
    COMMON_DATA_DIR / "Markers" / "Sorghum" / "sorghum_916genotypes_filtered_v4.vcf.gz",
)
VCF_916_SAMPLES: Path = _env_path(
    "SORGHUM_VCF_SAMPLES",
    COMMON_DATA_DIR / "Markers" / "Sorghum" / "sorghum_916genotypes_filtered_v4.samples.tsv",
)
PHENO_V24_DIR: Path = _env_path(
    "SORGHUM_PHENO_V24_DIR",
    COMMON_DATA_DIR / "Phenotypes" / "Sorghum" / "sorghum_trait_data_v2.4" / "per_location_traits",
)
EXPRESSION_DIR: Path = _env_path(
    "SORGHUM_EXPRESSION_DIR",
    COMMON_DATA_DIR / "Expression" / "Sorghum",
)
REF_FASTA: Path = _env_path(
    "SORGHUM_REF_FASTA",
    COMMON_DATA_DIR / "Reference" / "Sbicolor" / "v5.1" / "sorghum_v5.1.fa",
)
REF_GFF3: Path = _env_path(
    "SORGHUM_REF_GFF3",
    COMMON_DATA_DIR / "Reference" / "Sbicolor" / "v5.1" / "Sbicolor_730_v5.1.gene_exons.gff3",
)
REF_GFF3_GZ: Path = _env_path(
    "SORGHUM_REF_GFF3_GZ",
    COMMON_DATA_DIR / "Reference" / "Sbicolor" / "v5.1" / "Sbicolor_730_v5.1.gene_exons.gff3.gz",
)
ANNOTATION_INFO: Path = _env_path(
    "SORGHUM_ANNOTATION_INFO",
    COMMON_DATA_DIR / "Reference" / "Sbicolor" / "v5.1" / "Sbicolor_730_v5.1.P14.annotation_info.txt.gz",
)
GENE_FUNCTIONS_DB: Path = _env_path(
    "SORGHUM_GENE_FUNCTIONS",
    COMMON_DATA_DIR / "GeneFunctions" / "Sorghum" / "SorghumGeneFunctionsDatabase_v1" / "gene_summaries.tsv.gz",
)
GO_OBO: Path = _env_path(
    "SORGHUM_GO_OBO",
    COMMON_DATA_DIR / "Ontology" / "go.obo",
)
MA10_METADATA: Path = _env_path(
    "SORGHUM_MA10_METADATA",
    COMMON_DATA_DIR / "Metadata" / "panel_metadata.csv",
)
PANICLE_DIR: Path | None = (
    Path(os.environ["SORGHUM_PANICLE_DIR"]).expanduser()
    if os.environ.get("SORGHUM_PANICLE_DIR", "").strip()
    else None
)
MINIMAP2_BIN: str = os.environ.get("SORGHUM_MINIMAP2", "minimap2")
MINIPROT_BIN: str = os.environ.get("SORGHUM_MINIPROT", "miniprot")


def repo_path(*parts: str | os.PathLike[str]) -> Path:
    return REPO_ROOT.joinpath(*parts)


def data_path(*parts: str | os.PathLike[str]) -> Path:
    """Resolve a path under DATA_DIR, translating known top-level dataset aliases
    according to ``SORGHUM_DATA_LAYOUT`` and per-dataset ``SORGHUM_*_DIR`` overrides.
    """
    if not parts:
        return DATA_DIR
    rel = Path(*parts)
    if rel.is_absolute():
        return rel
    segs = rel.parts
    key = _ALIAS_TO_KEY.get(segs[0])
    if key is not None:
        return dataset_dir(key).joinpath(*segs[1:])
    return DATA_DIR.joinpath(*segs)


def common_path(*parts: str | os.PathLike[str]) -> Path:
    return COMMON_DATA_DIR.joinpath(*parts)


def hpc_path(*parts: str | os.PathLike[str]) -> Path:
    return HPC_DIR.joinpath(*parts)


def out_path(*parts: str | os.PathLike[str]) -> Path:
    return OUT_DIR.joinpath(*parts)


def fig_path(*parts: str | os.PathLike[str]) -> Path:
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    return FIGURES_DIR.joinpath(*parts)


def table_path(*parts: str | os.PathLike[str]) -> Path:
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    return TABLES_DIR.joinpath(*parts)


def ensure_lib_on_path() -> None:
    """Ensure the repository root and shared downstream lib directory are importable."""
    for p in (str(REPO_ROOT), str(DOWNSTREAM_LIB)):
        if p not in sys.path:
            sys.path.insert(0, p)
    if PANICLE_DIR is not None and str(PANICLE_DIR) not in sys.path:
        sys.path.insert(0, str(PANICLE_DIR))
