"""Shared helpers for LoF census Results items 2-4.

Every census table is read by column header name. Columns that may be absent in a given census
run (new r3 columns) are handled with `has()` checks, and the absence is written to
input_notes.tsv so the census owner sees it.

DRY-RUN NOTE: numbers produced from the 2026-10-26 r2 census are a dry run only and must not be
cited. The census is being rerun (r3) and re-reviewed.
"""
import gzip
import json
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import GO_OBO, VCF_916, common_path, data_path

DEFAULTS = {
    "A_DIR": str(data_path("comparative_v6", "outputs_v3_9")),
    "SB_ANNOT": str(data_path("comparative_v6", "data", "raw", "sorghum", "Sbicolor_730_v5.1.annotation_info.txt")),
    "SB_MODELS": str(data_path("comparative_v6", "data", "std", "Sbicolor.models.tsv")),
    "SB_FASTA": str(data_path("comparative_v6", "data", "raw", "sorghum", "Sbicolor_730_v5.0.fa")),
    "SB_DB": str(common_path("GeneFunctions", "Sorghum", "SorghumGeneFunctionsDatabase_v1", "sorghum_gene_function_lookup.sqlite")),
    "ZM_DB": str(common_path("GeneFunctions", "Maize", "MaizeGeneFunctionsDatabase_v2", "maize_gene_function_lookup.sqlite")),
    "GO_OBO": str(GO_OBO),
    "VCF": str(VCF_916),
}

# Same-name assembly/panel pairs that are different genotypes (PAPER_NOTES_B item 4). Also read
# from assembly_panel_mapping.tsv (status == mismatched_genotype); the union is used.
MISMATCHED_PAIRS = {"PI533869", "PI544069", "PI554648", "PI656031"}

# Y1 correction: the Sorghum DB's Y1 alias is wrong. Y1 = Sobic.001G398100.
Y1_GENE = "Sobic.001G398100"

LOF_SCOPE = "lof_calls"
CULT = "cultivated"
WILD = "wild_weedy_bicolor"
PURP = "PI536008"  # S. purpureosericeum; never cultivated, never wild bicolor

_notes = []


def note(item, kind, text):
    """Record an input problem / caveat for the census session."""
    _notes.append({"item": item, "kind": kind, "note": text})
    print(f"[{item}:{kind}] {text}", file=sys.stderr)


def write_notes(outdir, item):
    if not _notes:
        return
    p = os.path.join(outdir, f"input_notes_{item}.tsv")
    pd.DataFrame(_notes).drop_duplicates().to_csv(p, sep="\t", index=False)


def env(key):
    return os.environ.get(key, DEFAULTS[key])


def rpath(results, name):
    p = os.path.join(results, name)
    if not os.path.exists(p):
        raise FileNotFoundError(p)
    return p


def read_tsv(path, usecols=None, required=(), item="common"):
    """Read a TSV by header name. `usecols` may list optional columns; missing optional ones are
    noted, missing required ones raise."""
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
    dup = sorted({c for c in hdr if hdr.count(c) > 1})
    if dup:
        note(item, "duplicate_columns", f"{os.path.basename(path)} has duplicated column names {dup}; first occurrence used")
    miss_req = [c for c in required if c not in hdr]
    if miss_req:
        raise KeyError(f"{path} lacks required columns {miss_req}")
    cols = None
    if usecols is not None:
        want = list(dict.fromkeys(list(usecols) + list(required)))
        miss = [c for c in want if c not in hdr]
        for c in miss:
            note(item, "missing_column", f"{os.path.basename(path)} has no column '{c}' (optional; analysis adapts)")
        cols = [c for c in want if c in hdr]
    df = pd.read_csv(path, sep="\t", low_memory=False, usecols=cols)
    # pandas renames duplicated headers to name.1; drop the copies
    df = df[[c for c in df.columns if not re.search(r"\.\d+$", c) or c.rsplit(".", 1)[0] not in df.columns]]
    return df


def mismatched_pairs(results):
    m = read_tsv(rpath(results, "assembly_panel_mapping.tsv"))
    s = set(m.loc[m["status"].astype(str).str.startswith("mismatched"), "assembly"])
    if s != MISMATCHED_PAIRS:
        note("common", "mismatch_set", f"mapping file mismatched set {sorted(s)} differs from the expected {sorted(MISMATCHED_PAIRS)}; using the union")
    return s | MISMATCHED_PAIRS, m


def split_ids(x):
    if not isinstance(x, str) or not x:
        return []
    return [t for t in re.split(r"[,;]", x) if t]


def lesion_set(x):
    return set(split_ids(x))


def bh(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    if n == 0:
        return p
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1.0)
    return out


def load_gene_support():
    gs = read_tsv(os.path.join(env("A_DIR"), "gene_support.tsv"), item="A")
    return gs


def fmt(x, nd=3):
    if isinstance(x, float):
        return f"{x:.{nd}g}"
    return str(x)


def write_kv(path, rows):
    """rows: list of (section, key, value, note)."""
    pd.DataFrame(rows, columns=["section", "key", "value", "definition"]).to_csv(path, sep="\t", index=False)


def banner():
    """Status label written into every summary table. run_all.sh sets CENSUS_LABEL; without it the
    output is labelled a dry run."""
    return os.environ.get("CENSUS_LABEL") or (
        "DRY RUN on a pre-final census. These numbers must not be cited.")


def prev_results_dir(results):
    """Previous results directory named in compare_previous.tsv (env PREV_RESULTS overrides)."""
    if os.environ.get("PREV_RESULTS"):
        return os.environ["PREV_RESULTS"]
    p = os.path.join(results, "compare_previous.tsv")
    if os.path.exists(p):
        cp = pd.read_csv(p, sep="\t")
        if "previous" in cp and cp["previous"].notna().any():
            return cp["previous"].dropna().iloc[0]
    return None


def rescue_only_rows(results, item="common"):
    """lof_calls LoF rows that were intact in the previous run and now carry a homopolymer or
    error-prone panel rescue (homopolymer_indel_panel_supported / error_prone_indel_panel_supported).
    This is the accepted C1 issue (decisions.log C-17; review_C_results_claude.md finding 6: 452 rows,
    86 units, 232 lesion rows, rescues resting mostly on count-1 Illumina reads).
    Returns a DataFrame (unit, assembly, rescue) or None when the inputs are missing."""
    prev = prev_results_dir(results)
    cols = ["unit", "assembly", "call_scope", "status", "homopolymer_indel_panel_supported",
            "error_prone_indel_panel_supported"]
    cur = read_tsv(rpath(results, "assembly_calls.tsv.gz"), usecols=cols, required=["unit", "assembly", "status"], item=item)
    if "homopolymer_indel_panel_supported" not in cur or "error_prone_indel_panel_supported" not in cur:
        return None
    if not prev or not os.path.exists(os.path.join(prev, "assembly_calls.tsv.gz")):
        note(item, "no_previous", "previous results dir not found; rescue-only rows cannot be identified")
        return None
    old = read_tsv(os.path.join(prev, "assembly_calls.tsv.gz"), usecols=["unit", "assembly", "call_scope", "status"],
                   required=["unit", "assembly", "status"], item=item)
    cur = cur[(cur.call_scope == LOF_SCOPE) & (cur.status == "LoF")]
    hp = cur.homopolymer_indel_panel_supported.fillna("").astype(str).str.len() > 0
    ep = cur.error_prone_indel_panel_supported.fillna("").astype(str).str.len() > 0
    cur = cur.assign(rescue=np.where(ep, "error_prone", np.where(hp, "homopolymer", "")))
    cur = cur[hp | ep]
    old = old[old.call_scope == LOF_SCOPE][["unit", "assembly", "status"]].rename(columns={"status": "prev_status"})
    m = cur.merge(old, on=["unit", "assembly"], how="left")
    r = m[m.prev_status == "intact"][["unit", "assembly", "rescue"]]
    return r
