#!/usr/bin/env python3
"""Prepare classes, curated gene sets, and staged SG2021 expression inputs for trans-expression scans.

Consolidates:
  - classes:   Write pooled-class files (Y1, SbLAC14, chr1 67.95)
  - gene_sets: Build curated phenylpropanoid/flavonoid/pigment-regulator gene sets
  - inputs:    Stage SG2021 leaf expression matrix and verify PANICLE cohort alignment

Usage:
  python 01_prep_trans_expr.py [--step all|classes|gene_sets|inputs]
"""

from __future__ import annotations

import argparse
from pathlib import Path
from shutil import copyfile
import sys

import numpy as np
import pandas as pd

_HERE = Path(__file__).resolve().parent
_REPO_ROOT = _HERE.parents[2]
for p in (str(_REPO_ROOT), str(_HERE)):
    if p not in sys.path:
        sys.path.insert(0, p)

from paths import ANNOTATION_INFO, GENE_FUNCTIONS_DB, data_path
import transexpr_lib as T


def step_classes() -> None:
    out = Path(T.W) / "config" / "classes"
    out.mkdir(parents=True, exist_ok=True)

    y = pd.read_csv(data_path("v4_lof_calls", "y1", "results", "y1_allele_calls_v2_916.tsv"), sep="\t")
    mp = {c: "LoF" for c in ["y1ww", "copia", "rtx430", "acc41del", "ins7759"]}
    mp.update({"intact": "WT", "intron2_del": "WT", "ambiguous": "NA"})
    pd.DataFrame({"line": y.line, "class": y.class_v2.map(mp), "source_class": y.class_v2}).to_csv(
        out / "Y1_pooledLoF.tsv", sep="\t", index=False
    )

    q = pd.read_csv(data_path("v4_lof_calls", "lac14", "fill", "q216_filled_calls.tsv"), sep="\t")
    src = pd.Series("WT", index=q.line)
    src[q.set_index("line").filled == 2] = "Q216*"
    src["PI656086"] = "Q199*"
    with open(data_path("v4_lof_calls", "lac14", "gwas", "lesion_kmer_typing.tsv")) as fh:
        for line in list(fh)[1:]:
            t = line.rstrip("\n").split("\t")
            if "G236000" in t[0] and "Grassl" not in t[0] and t[4] != "NA" and int(t[4]) < 60 and len(t) > 5 and t[5]:
                for ln in t[5].split(","):
                    if ln in src.index:
                        src[ln] = (src[ln] + "+" if src[ln] != "WT" else "") + t[0].split("_", 2)[-1]
    assert q.filled.notna().all()
    pd.DataFrame({"line": src.index, "class": np.where(src == "WT", "WT", "LoF"), "source_class": src.values}).to_csv(
        out / "SbLAC14_pooledLoF.tsv", sep="\t", index=False
    )

    m = pd.read_csv(data_path("v4_downstream", "candidate_followup", "chr1_6795", "markers_v4.tsv"), sep="\t")
    c = m.LTR13kb_2junction_kmer.map({2: "LoF", 0: "WT"}).fillna("NA")
    pd.DataFrame({
        "line": m.line, "class": c,
        "source_class": m.LTR13kb_2junction_kmer.map({2: "LTR13kb_carrier", 0: "no_LTR"}),
    }).to_csv(out / "chr1_6795_LTRcarrier.tsv", sep="\t", index=False)


def step_gene_sets() -> None:
    out_path = Path(T.W) / "config" / "gene_sets.tsv"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    enz = {
        "K10775": "PAL", "K13064": "PTAL", "K00487": "C4H", "K01904": "4CL",
        "K00660": "CHS", "K01859": "CHI", "K00475": "F3H", "K05280": "F3'H", "K13083": "F3'5'H",
        "K13082": "DFR/FNR", "K05277": "ANS", "K13081": "LAR", "K08695": "ANR", "K05278": "FLS", "K12930": "UFGT (A3GT)",
        "K13065": "HCT", "K09754": "C3'H", "K00588": "CCoAOMT", "K09753": "CCR", "K13066": "COMT", "K00083": "CAD", "K09755": "F5H",
        "K05909": "laccase",
        "K02291": "PSY", "K02293": "PDS", "K00514": "ZDS", "K09835": "CRTISO", "K15744": "Z-ISO",
        "K06443": "LCYB", "K06444": "LCYE", "K15746": "BCH", "K09837": "CYP97", "K09838": "ZEP",
    }
    sets = {
        "phenylpropanoid_entry": ["K10775", "K13064", "K00487", "K01904"],
        "flavonoid_core": ["K00660", "K01859", "K00475", "K05280", "K13083", "K13082", "K05277", "K13081", "K08695", "K05278"],
        "flavonoid_early": ["K00660", "K01859", "K00475", "K05280", "K13083"],
        "anthocyanin_3DA_late": ["K13082", "K05277", "K12930"],
        "proanthocyanidin": ["K13081", "K08695"],
        "monolignol": ["K13065", "K09754", "K00588", "K09753", "K13066", "K00083", "K09755"],
        "laccase": ["K05909"],
        "carotenoid": ["K02291", "K02293", "K00514", "K09835", "K15744", "K06443", "K06444", "K15746", "K09837", "K09838"],
    }
    a = pd.read_csv(ANNOTATION_INFO, sep="\t", dtype=str).fillna("").drop_duplicates("locusName")
    a["kos"] = a.KO.str.replace(",", " ").str.split()
    rows = []
    for s, kos in sets.items():
        for _, r in a.iterrows():
            hit = [k for k in r.kos if k in kos]
            if hit:
                rows.append((s, r.locusName, "/".join(enz[k] for k in hit), ",".join(hit), "KEGG KO (Phytozome v14 annotation_info)"))
    db = pd.read_csv(GENE_FUNCTIONS_DB, sep="\t")
    txt = db.function_phrase.fillna("") + " " + db.function_sentence.fillna("")
    reg = (
        txt.str.contains(r"\bMYB|R2R3|bHLH|basic helix|WD40|WD-40|WD repeat", case=False, regex=True)
        & txt.str.contains(r"flavon|anthocyan|tannin|proanthocyan|phlobaphene|pigment|pericarp|seed colou?r|grain colou?r|testa", case=False, regex=True)
    )
    named = {"Sobic.001G398100": "Y1 (MYB)", "Sobic.004G280800": "Tan1 (WD40)", "Sobic.002G076600": "Tan2 (bHLH)"}
    regs = dict(zip(db.gene_id[reg], db.function_phrase[reg].fillna("")))
    regs.update(named)
    for g, n in sorted(regs.items()):
        rows.append(("pigment_regulators", g, n[:80], "", "named" if g in named else "gene-function DB text query (MYB/bHLH/WD40 + pigment terms)"))
    pd.DataFrame(rows, columns=["set", "gene", "enzyme", "KO", "source"]).to_csv(out_path, sep="\t", index=False)


def step_inputs() -> None:
    out = Path(T.W)
    baseline = data_path("v4_downstream", "paper_figures", "trans_expr")
    with np.load(baseline / "data" / "expr_SG2021_leaf.npz", allow_pickle=True) as expr:
        lines = expr["lines"]
    with np.load(T.MODEL) as model:
        ids = model["ids"]
        if len(lines) != 659 or len(ids) != len(lines) or set(ids) != set(lines):
            raise ValueError("Prepared expression does not match the shared 659-line PANICLE model")
        if model["pcs"].shape != (len(lines), 5):
            raise ValueError("Expected five PANICLE PCs")
    predictors = pd.read_csv(baseline / "data" / "predictors.tsv", sep="\t", index_col=0)
    if not set(lines).issubset(predictors.index) or set(predictors) != {a["id"] for a in T.cfg()["analyses"]}:
        raise ValueError("Prepared expression lines or configured analyses lack predictors")
    for folder, names in {
        "data": ("expr_SG2021_leaf.npz", "predictors.tsv", "genes.tsv"),
        "results": ("sample_mapping.tsv", "n_per_class.tsv"),
    }.items():
        (out / folder).mkdir(parents=True, exist_ok=True)
        for name in names:
            copyfile(baseline / folder / name, out / folder / name)
    print(f"Prepared {len(lines)} SG2021 leaf lines using {T.MODEL}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--step", choices=["all", "classes", "gene_sets", "inputs"], default="all")
    args = parser.parse_args()
    if args.step in ("all", "classes"):
        step_classes()
    if args.step in ("all", "gene_sets"):
        step_gene_sets()
    if args.step in ("all", "inputs"):
        step_inputs()


if __name__ == "__main__":
    main()
