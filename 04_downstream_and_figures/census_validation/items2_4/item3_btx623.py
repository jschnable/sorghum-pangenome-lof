#!/usr/bin/env python3
"""Item 3: genes where BTx623 is LoF.

Usage: item3_btx623.py RESULTS_DIR OUT_DIR

Classes (headline scope: call_scope lof_calls, role primary):
  a_no_intact_cultivated_observed   BTx623 row status LoF and no cultivated assembly intact (>=1 cultivated LoF).
                       Domestication pattern flagged when >=1 wild/weedy bicolor (or PI536008) is intact.
  a_prime_set_aside_no_intact_sorghum  set aside by the census (no_intact_sorghum_allele.tsv) with A status 'disrupted':
                       Workflow A says the BTx623 model is broken relative to the outgroups and no
                       intact allele was found in any of the 108 assemblies (wild included). Separate
                       class; never in the headline.
  b_segregating        BTx623 row status LoF and >=1 cultivated assembly intact.
Context only: BTx623 LoF rows in other call scopes (association_unconfirmed, missing_assembly_only),
and set-aside units whose A status is 'matches' (not BTx623-LoF).

Enrichment: GO (Phytozome v5.1, propagated with the GO OBO) and Pfam, one-sided Fisher, BH FDR,
background = all units tested in lof_calls (primary, Sobic IDs). Plus a keyword test: share of genes
whose syntenic maize/rice ortholog records hit a domestication-syndrome keyword, vs the background.
Domestication candidates: group (a) genes (both a-classes) with keyword hits, quoting the records.
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (CULT, LOF_SCOPE, PURP, WILD, banner, env, load_gene_support, note, read_tsv,
                    rescue_only_rows, rpath, write_kv, write_notes)
from funcdb import (FuncDB, enrich, function_record, gene_go, gene_pfam, keyword_hits,
                    ortholog_ids, rice_deflines)

ITEM = "item3"


def main(results, out):
    od = os.path.join(out, ITEM)
    os.makedirs(od, exist_ok=True)
    gsum = read_tsv(rpath(results, "gene_summary.tsv"), item=ITEM)
    a = read_tsv(rpath(results, "assembly_calls.tsv.gz"),
                 usecols=["unit", "gene", "role", "call_scope", "a_status", "template_basis", "assembly",
                          "status", "status_reason", "lesion_type", "event_ids", "donor", "set_aside", "taxon_group",
                          "A_break_local_identity", "A_ortholog_set_flag", "A_threshold_only_with_rice",
                          "A_same_lesion_as"],
                 required=["unit", "assembly", "status", "call_scope"], item=ITEM)
    bt = a[a.assembly == "BTx623"]
    rows = [("info", "status", banner(), "")]
    ctx = bt[bt.status == "LoF"].groupby(["call_scope", "a_status"]).size()
    for (sc, st), n in ctx.items():
        rows.append(("BTx623_LoF_rows_by_scope", f"{sc}|{st}", int(n), "context; only lof_calls is the headline"))

    lc = gsum[(gsum.call_scope == LOF_SCOPE) & (gsum.role == "primary")].copy()
    btl = bt[(bt.call_scope == LOF_SCOPE) & (bt.role == "primary") & (bt.status == "LoF")]
    lc = lc.merge(btl[["unit", "lesion_type", "status_reason", "donor"]].rename(
        columns={"lesion_type": "BTx623_lesion_type", "donor": "BTx623_row_donor"}), on="unit", how="left")
    lc["BTx623_LoF"] = lc.unit.isin(set(btl.unit))
    if (lc.BTx623_LoF != (lc.BTx623_status == "LoF")).any():
        note(ITEM, "inconsistency", "gene_summary BTx623_status disagrees with the BTx623 assembly_calls row for "
             f"{int((lc.BTx623_LoF != (lc.BTx623_status == 'LoF')).sum())} units")
    for c in ["cultivated_intact", "cultivated_LoF", "cultivated_uncertain", "wild_weedy_bicolor_intact",
              "wild_weedy_bicolor_LoF", "PI536008_intact", "PI536008_LoF"]:
        lc[c] = pd.to_numeric(lc[c], errors="coerce").fillna(0).astype(int)

    b_lof = lc[lc.BTx623_LoF].copy()
    b_lof["class"] = np.where(b_lof.cultivated_intact == 0, "a_no_intact_cultivated_observed", "b_segregating")
    b_lof["domestication_pattern(wild_or_PI536008_intact)"] = (b_lof["class"] == "a_no_intact_cultivated_observed") & (
        (b_lof.wild_weedy_bicolor_intact > 0) | (b_lof.PI536008_intact > 0))
    b_lof["cultivated_LoF_freq_among_called"] = b_lof.cultivated_LoF / (b_lof.cultivated_LoF + b_lof.cultivated_intact)
    b_lof["BTx623_allele_is_cultivated_majority"] = b_lof.cultivated_LoF > b_lof.cultivated_intact
    b_lof["n_cultivated_called"] = b_lof.cultivated_LoF + b_lof.cultivated_intact
    # census wording: 'no intact cultivated allele observed'; 'fixed in cultivated' only when LoF is the majority
    b_lof["fixed_in_cultivated(LoF_majority)"] = (b_lof.cultivated_intact == 0) & (b_lof.cultivated_LoF > b_lof.cultivated_uncertain)
    # dependence on the accepted C1 hp/ep rescue class (C-17)
    rr = rescue_only_rows(results, ITEM)
    if rr is not None:
        rows.append(("C1_rescue_issue", "lof_calls_rows_intact_to_LoF_by_hp_ep_rescue", len(rr),
                     f"units {rr.unit.nunique()}; owner quotes 452 rows / 86 units (review_C_results_claude.md finding 6)"))
        if len(rr) != 452:
            note(ITEM, "rescue_count", f"recomputed {len(rr)} intact->LoF rescue rows vs 452 quoted")
        rset = set(zip(rr.unit, rr.assembly))
        cl_rows = a[(a.call_scope == LOF_SCOPE) & (a.status == "LoF") & (a.taxon_group == CULT)][["unit", "assembly"]]
        cl_rows = cl_rows.assign(resc=[(u, x) in rset for u, x in zip(cl_rows.unit, cl_rows.assembly)])
        g = cl_rows.groupby("unit").resc.agg(["sum", "size"])
        b_lof["cult_LoF_rows_from_C1_rescue"] = b_lof.unit.map(g["sum"]).fillna(0).astype(int)
        b_lof["depends_only_on_C1_rescue"] = b_lof.unit.map((g["sum"] == g["size"]) & (g["size"] > 0)).fillna(False)

    b_lof["near_fixed_cultivated(freq>=0.95)"] = b_lof.cultivated_LoF_freq_among_called >= 0.95
    # domestication-pattern statistic: intact share in wild/weedy bicolor vs cultivated (one-sided Fisher)
    b_lof["wild_vs_cultivated_intact_fisher_p"] = [
        fisher_exact([[wi, wl], [ci, cl_]], alternative="greater")[1] if (wi + wl) > 0 else np.nan
        for wi, wl, ci, cl_ in zip(b_lof.wild_weedy_bicolor_intact, b_lof.wild_weedy_bicolor_LoF,
                                   b_lof.cultivated_intact, b_lof.cultivated_LoF)]

    # set-aside class
    ni = read_tsv(rpath(results, "no_intact_sorghum_allele.tsv"), item=ITEM)
    ni_l = ni[(ni.call_scope == LOF_SCOPE)]
    ni_d = ni_l.copy()  # all set-aside lof_calls units (class a'; A disrupted and A matches)
    ni_d["class"] = "a_prime_set_aside_no_intact_sorghum"
    ni_other = ni_l[ni_l.a_status != "disrupted"]
    overlap = set(ni_d.unit) & set(b_lof.unit)
    if overlap:
        note(ITEM, "overlap", f"{len(overlap)} units both BTx623-LoF and set aside: {sorted(overlap)[:5]}")
    # fixed_in_pangenome cross-check
    fx = read_tsv(rpath(results, "fixed_in_pangenome.tsv"), item=ITEM)
    fx_l = set(fx[(fx.call_scope == LOF_SCOPE)].unit)
    mine_fixed = set(b_lof[b_lof["class"] == "a_no_intact_cultivated_observed"].unit)
    for r in fx.itertuples():
        nl = pd.to_numeric(getattr(r, "cultivated_LoF", np.nan), errors="coerce")
        if pd.notna(nl) and nl < 10 and "fixed" in str(getattr(r, "label", "")):
            note(ITEM, "weak_fixed_label", f"fixed_in_pangenome.tsv labels {r.unit} '{r.label}' with only {int(nl)} cultivated LoF "
                 f"call(s) ({getattr(r, 'cultivated_uncertain', '?')} uncertain); 'fixed' rests on <10 scored lines")
    rows += [
        ("lof_calls", "units_tested", lc.unit.nunique(), "background for enrichment"),
        ("lof_calls", "BTx623_LoF_units", len(b_lof), "BTx623 assembly row status LoF"),
        ("lof_calls", "BTx623_LoF_units_by_A_status", b_lof.a_status.value_counts().to_dict(), "Workflow A v3.7 status"),
        ("a_no_intact_cultivated_observed", "units", int((b_lof["class"] == "a_no_intact_cultivated_observed").sum()), "no cultivated intact"),
        ("a_no_intact_cultivated_observed", "units_A_disrupted", int(((b_lof["class"] == "a_no_intact_cultivated_observed") & (b_lof.a_status == "disrupted")).sum()), "outgroup-supported"),
        ("a_no_intact_cultivated_observed", "units_with_domestication_pattern", int(b_lof["domestication_pattern(wild_or_PI536008_intact)"].sum()), "intact in >=1 wild/weedy bicolor or PI536008"),
        ("a_no_intact_cultivated_observed", "units_wild_weedy_intact>=1", int(((b_lof["class"] == "a_no_intact_cultivated_observed") & (b_lof.wild_weedy_bicolor_intact > 0)).sum()), ""),
        ("a_no_intact_cultivated_observed", "crosscheck_fixed_in_pangenome(lof_calls)", f"fixed_in_pangenome={sorted(fx_l)}; mine={sorted(mine_fixed)}", ""),
        ("a_prime_set_aside_no_intact_sorghum", "units(set_aside)", len(ni_d), "no intact allele in any of 108 assemblies"),
        ("a_prime_set_aside_no_intact_sorghum", "units_where_>=1_cultivated_shares_BTx623_A_lesion",
         int((pd.to_numeric(ni_d.cultivated_share_BTx623_A_lesion, errors="coerce") > 0).sum()), ""),
        ("a_prime_set_aside_no_intact_sorghum", "units_where_>=1_wild_weedy_shares_BTx623_A_lesion",
         int((pd.to_numeric(ni_d.wild_weedy_bicolor_share_BTx623_A_lesion, errors="coerce") > 0).sum()), ""),
        ("a_prime_set_aside_no_intact_sorghum", "units_where_PI536008_shares_BTx623_A_lesion",
         int((pd.to_numeric(ni_d.PI536008_share_BTx623_A_lesion, errors="coerce") > 0).sum()), "lesion predates the S. bicolor/S. purpureosericeum split"),
        ("a_prime_set_aside_no_intact_sorghum", "units_all_cultivated_not_assessed",
         int((pd.to_numeric(ni_d.cultivated_other_not_assessed, errors="coerce") == pd.to_numeric(ni_d.cultivated_n, errors="coerce")).sum()),
         "no cultivated assembly was assessed for the BTx623 lesion (status set aside before allele test)"),
        ("a_prime_set_aside_no_intact_sorghum", "units_by_A_status", ni_d.a_status.value_counts().to_dict(),
         "A 'matches' set-aside units are not outgroup-supported BTx623 breaks"),
        ("b_segregating", "units", int((b_lof["class"] == "b_segregating").sum()), ">=1 cultivated intact"),
        ("b_segregating", "units_A_disrupted", int(((b_lof["class"] == "b_segregating") & (b_lof.a_status == "disrupted")).sum()), ""),
        ("b_segregating", "units_BTx623_allele_majority_in_cultivated", int((b_lof["class"].eq("b_segregating") & b_lof.BTx623_allele_is_cultivated_majority).sum()), "cultivated LoF > cultivated intact"),
        ("b_segregating", "median_cultivated_LoF_freq", round(float(b_lof.loc[b_lof["class"] == "b_segregating", "cultivated_LoF_freq_among_called"].median()), 3), "among called"),
    ]
    nf = b_lof[b_lof["near_fixed_cultivated(freq>=0.95)"]]
    rows += [("near_fixed", "BTx623_LoF_units_cultivated_freq>=0.95", len(nf), "includes a_no_intact_cultivated_observed"),
             ("near_fixed", "of_which_wild_weedy_intact>=1", int((nf.wild_weedy_bicolor_intact > 0).sum()), ""),
             ("near_fixed", "of_which_wild_weedy_intact_majority", int((nf.wild_weedy_bicolor_intact > nf.wild_weedy_bicolor_LoF).sum()),
              "domestication pattern proper: wild/weedy mostly intact"),
             ("domestication_pattern", "BTx623_LoF_units_wild_vs_cultivated_intact_p<0.05",
              int((b_lof.wild_vs_cultivated_intact_fisher_p < 0.05).sum()), "one-sided Fisher, wild/weedy (n<=6) more intact than cultivated; uncorrected")]
    maj = lc[(lc.cultivated_LoF > lc.cultivated_intact) & (lc.cultivated_LoF > 0)]
    rows.append(("caveat", "units_where_LoF_is_cultivated_majority(all lof_calls)", len(maj),
                 "paper notes quote 209 genes (LoF allele = majority sorghum allele); compare"))

    # ------------- per-gene tables -------------
    gs = load_gene_support().set_index("gene")
    fdb = FuncDB()
    rdl = rice_deflines(env("SB_ANNOT"))
    keep_cols = ["unit", "gene", "class", "a_status", "template_source", "BTx623_lesion_type", "cultivated_intact",
                 "cultivated_LoF", "cultivated_uncertain", "wild_weedy_bicolor_intact", "wild_weedy_bicolor_LoF",
                 "PI536008_intact", "PI536008_LoF", "domestication_pattern(wild_or_PI536008_intact)",
                 "cultivated_LoF_freq_among_called", "n_cultivated_called", "near_fixed_cultivated(freq>=0.95)",
                 "wild_vs_cultivated_intact_fisher_p", "fixed_in_cultivated(LoF_majority)", "cult_LoF_rows_from_C1_rescue",
                 "depends_only_on_C1_rescue", "A_break_local_identity", "A_ortholog_set_flag",
                 "A_threshold_only_with_rice", "A_same_lesion_as", "panel_n_supported"]
    tabA = b_lof[[c for c in keep_cols if c in b_lof.columns]]
    ni_cols = ["unit", "gene", "class", "a_status", "A_lesion_type", "A_break_position_frac", "BTx623_lesions_matching_A",
               "cultivated_share_BTx623_A_lesion", "cultivated_present_not_sharing", "cultivated_absent",
               "cultivated_other_not_assessed", "wild_weedy_bicolor_share_BTx623_A_lesion",
               "wild_weedy_bicolor_present_not_sharing", "wild_weedy_bicolor_other_not_assessed",
               "PI536008_share_BTx623_A_lesion", "PI536008_present_not_sharing", "A_break_local_identity",
               "A_ortholog_set_flag", "A_threshold_only_with_rice", "A_same_lesion_as"]
    tabN = ni_d[[c for c in ni_cols if c in ni_d.columns]]
    allg = pd.concat([tabA, tabN], ignore_index=True, sort=False)
    gsup_cols = ["tier", "n_species_intact_syntenic_nonrice"]
    for c in gsup_cols:
        allg[f"A_{c}"] = allg.gene.map(gs[c]) if c in gs.columns else np.nan
    recs = [function_record(g, gs.loc[g].to_dict() if g in gs.index else None, fdb, rdl) for g in allg.gene]
    fr = pd.DataFrame(recs).drop(columns=["gene"])
    allg = pd.concat([allg.reset_index(drop=True), fr], axis=1)
    allg.sort_values(["class", "gene"]).to_csv(os.path.join(od, "item3_btx623_lof_genes.tsv"), sep="\t", index=False)
    cand = allg[allg["class"].str.startswith("a_") & (allg["domestication_categories(maize/rice)"] != "")]
    cand.sort_values(["class", "gene"]).to_csv(os.path.join(od, "item3a_domestication_candidates.tsv"), sep="\t", index=False)
    rows += [("a_all", "units_with_maize_or_rice_domestication_keyword", len(cand), "keyword screen; manual review required"),
             ("a_all", "units_with_maize_syntenic_ortholog", int((allg["class"].str.startswith("a_") & (allg.maize_syntenic_orthologs != "")).sum()), ""),
             ("a_all", "units_with_rice_syntenic_ortholog", int((allg["class"].str.startswith("a_") & (allg.rice_syntenic_orthologs != "")).sum()), "")]

    # ------------- enrichment -------------
    bg = set(lc.gene)
    g2go, gonames, gons = gene_go(env("SB_ANNOT"), env("GO_OBO"))
    g2pf = gene_pfam(env("SB_ANNOT"))
    sets = {"a_no_intact_cultivated_observed": set(b_lof.loc[b_lof["class"] == "a_no_intact_cultivated_observed", "gene"]),
            "a_prime_set_aside_no_intact_sorghum": set(ni_d.gene),
            "a_all": set(b_lof.loc[b_lof["class"] == "a_no_intact_cultivated_observed", "gene"]) | set(ni_d.gene),
            "b_segregating": set(b_lof.loc[b_lof["class"] == "b_segregating", "gene"]),
            "all_BTx623_LoF(a_all+b)": set(b_lof.gene) | set(ni_d.gene)}
    enr = []
    for nm, s in sets.items():
        for lab, g2t in [("GO", g2go), ("Pfam", g2pf)]:
            d = enrich(s, bg, g2t, gonames if lab == "GO" else None, gons if lab == "GO" else None, label=lab)
            if len(d):
                d.insert(0, "gene_set", nm)
                enr.append(d)
    enr = pd.concat(enr) if enr else pd.DataFrame()
    enr.to_csv(os.path.join(od, "item3_enrichment_GO_Pfam.tsv"), sep="\t", index=False)
    for nm in sets:
        sub = enr[enr.gene_set == nm] if len(enr) else enr
        rows.append(("enrichment", f"{nm}:n_genes_in_background", len(sets[nm] & bg), ""))
        rows.append(("enrichment", f"{nm}:terms_FDR<0.05", int(sub.reportable.sum()) if len(sub) else 0,
                     "GO+Pfam, >=2 test genes, BH over terms with >=5 background genes"))

    # keyword test on maize/rice ortholog records: set vs background (genes with >=1 syntenic ortholog record)
    kw_rows = []
    bg_rec = {}
    for g in bg:
        row = gs.loc[g].to_dict() if g in gs.index else None
        zm = ortholog_ids(row, "Zmays")
        txt = " ".join(" ".join(y for y in r[2:5] if y) for r in (fdb.rec("zm", z) for z in zm) if r)
        b = rdl.get(g)
        if b and b[0] in ortholog_ids(row, "Osativa"):
            txt += " " + b[1]
        if txt.strip():
            bg_rec[g] = set(keyword_hits(txt))
    for nm, s in sets.items():
        ss = set(s) & set(bg_rec)
        for cat in ["ANY"] + sorted({k for v in bg_rec.values() for k in v}):
            f = (lambda v: len(v) > 0) if cat == "ANY" else (lambda v, c=cat: c in v)
            t1 = sum(f(bg_rec[g]) for g in ss)
            b1 = sum(f(v) for v in bg_rec.values())
            p = fisher_exact([[t1, len(ss) - t1], [b1 - t1, len(bg_rec) - len(ss) - b1 + t1]], alternative="greater")[1]
            kw_rows.append({"gene_set": nm, "category": cat, "n_set_with_record": len(ss), "n_set_hit": t1,
                            "n_bg_with_record": len(bg_rec), "n_bg_hit": b1, "p_greater": p})
    kw = pd.DataFrame(kw_rows)
    from common import bh
    kw["fdr_bh_within_set"] = kw.groupby("gene_set")["p_greater"].transform(lambda p: bh(p.values))
    kw.to_csv(os.path.join(od, "item3_domestication_keyword_test.tsv"), sep="\t", index=False)
    write_kv(os.path.join(od, "item3_summary.tsv"), rows)
    write_notes(od, ITEM)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
