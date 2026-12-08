#!/usr/bin/env python3
"""Item 4: is LoF more common in genes with little or no syntenic outgroup support?
Then: well-supported LoF alleles in syntenic, conserved genes.

Usage: item4_bias.py RESULTS_DIR OUT_DIR

Outgroup support comes from Workflow A v3.7 gene_support.tsv: `tier` (conserved, andropogoneae_only,
panicoid_non_andropogoneae, weak, sorghum_specific) and `n_species_intact_syntenic_nonrice` (0-7).
DESIGN LIMIT: the census only tests genes that have an outgroup-anchored model, so A's
`sorghum_specific` genes (no syntenic outgroup ortholog) are essentially absent from lof_calls. The
test is therefore a gradient test among tested genes (support breadth 1..7 species, and tier), not
sorghum-specific vs syntenic. Counts of untested sorghum-specific genes are reported.

Analyses (cultivated assemblies; lof_calls, role primary):
  1. per-gene LoF prevalence by support class (any cultivated LoF; LoF calls / called).
  2. binomial GLM (overdispersion-scaled) of cultivated LoF calls out of called rows on support
     breadth, with log CDS length (template_len), CDS exon count (BTx623 v5.1) and the gene's
     cultivated uncertain fraction as covariates.
  3. assembly-quality control: (a) the same GLM using only non-error-prone assemblies in the lower
     half of census frameshift rate; (b) second-headline calls only; (c) per-assembly paired
     comparison (low-support vs conserved LoF rate within each assembly; Wilcoxon signed-rank).
  4. well-supported LoF alleles in conserved syntenic genes (table; see filters in the header).
"""
import json
import os
import sys

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import wilcoxon

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (CULT, LOF_SCOPE, banner, env, load_gene_support, mismatched_pairs, note, read_tsv,
                    rescue_only_rows, rpath, split_ids, write_kv, write_notes)
from funcdb import FuncDB, ortholog_ids

ITEM = "item4"
KAFIRIN_ARRAY = ("Sobic.005G192600", "Sobic.005G193260")  # chr5 tandem array with CN artifacts


def support_class(n):
    if pd.isna(n):
        return "NA"
    n = int(n)
    return "0-2" if n <= 2 else "3-4" if n <= 4 else "5-6" if n <= 6 else "7"


def glm(df, label):
    d = df[(df.called > 0)].dropna(subset=["log_len", "n_cds", "unc_frac", "nsp"]).copy()
    d["lowsupport_0_2"] = (d.nsp <= 2).astype(float)
    d["support_3_4"] = d.nsp.between(3, 4).astype(float)
    d["support_5_6"] = d.nsp.between(5, 6).astype(float)
    X = sm.add_constant(d[["lowsupport_0_2", "support_3_4", "support_5_6", "log_len", "n_cds", "unc_frac"]])
    out = []
    fits = [("counts_binomial_X2scaled", sm.GLM(np.column_stack([d.lof, d.called - d.lof]), X,
                                                family=sm.families.Binomial()).fit(scale="X2")),
            ("gene_any_LoF_logit", sm.GLM((d.lof > 0).astype(float), X.assign(log_called=np.log(d.called)),
                                          family=sm.families.Binomial()).fit())]
    for kind, res in fits:
        ci = res.conf_int()
        for k in res.params.index:
            out.append({"model": label, "response": kind, "term": k, "coef": res.params[k], "OR": np.exp(res.params[k]),
                        "OR_lo95": np.exp(ci.loc[k, 0]), "OR_hi95": np.exp(ci.loc[k, 1]),
                        "p": res.pvalues[k], "n_genes": len(d), "reference": "support = 7 species"})
    return out


def main(results, out):
    od = os.path.join(out, ITEM)
    os.makedirs(od, exist_ok=True)
    mism, mapping = mismatched_pairs(results)
    gs = load_gene_support()
    gsi = gs.set_index("gene")
    gsum = read_tsv(rpath(results, "gene_summary.tsv"), item=ITEM)
    rows = [("info", "status", banner(), "")]

    # which A tiers reach the census at all
    m = gs[["gene", "tier", "n_species_intact_syntenic_nonrice"]].merge(
        gsum[gsum.role == "primary"][["gene", "call_scope"]], on="gene", how="left")
    m["call_scope"] = m.call_scope.fillna("not_in_census")
    ct = pd.crosstab(m.tier, m.call_scope)
    ct.to_csv(os.path.join(od, "item4_A_tier_by_call_scope.tsv"), sep="\t")
    n_ss = int((gs.tier == "sorghum_specific").sum())
    n_ss_lof = int(((m.tier == "sorghum_specific") & (m.call_scope == LOF_SCOPE)).sum())
    rows += [("design", "A_sorghum_specific_genes", n_ss, "no syntenic outgroup ortholog (Workflow A v3.7)"),
             ("design", "A_sorghum_specific_genes_in_lof_calls", n_ss_lof, "LoF-tested; the direct test is impossible when ~0"),
             ("design", "A_sorghum_specific_genes_in_any_census_scope", int(((m.tier == "sorghum_specific") & (m.call_scope != "not_in_census")).sum()), "")]
    if n_ss_lof < 30:
        note(ITEM, "design_limit", f"only {n_ss_lof} of {n_ss} A sorghum_specific genes are in lof_calls: "
             "sorghum-specific vs syntenic cannot be tested directly; gradient over support breadth used instead")

    # ---- per-gene table ----
    lc = gsum[(gsum.call_scope == LOF_SCOPE) & (gsum.role == "primary")].copy()
    for c in ["cultivated_intact", "cultivated_LoF", "cultivated_uncertain", "template_len"]:
        lc[c] = pd.to_numeric(lc[c], errors="coerce")
    lc["tier"] = lc.gene.map(gsi["tier"])
    lc["nsp"] = lc.gene.map(gsi["n_species_intact_syntenic_nonrice"])
    lc["rice_syntenic"] = lc.gene.map(gsi["Osativa_status"]).eq("1_syntenic_ortholog")
    lc["support"] = lc.nsp.map(support_class)
    mod = read_tsv(env("SB_MODELS"), usecols=["gene", "n_cds"], item=ITEM)
    lc["n_cds"] = lc.gene.map(mod.drop_duplicates("gene").set_index("gene")["n_cds"])
    lc["log_len"] = np.log(lc.template_len)
    lc["called"] = lc.cultivated_intact + lc.cultivated_LoF
    lc["lof"] = lc.cultivated_LoF
    lc["unc_frac"] = lc.cultivated_uncertain / (lc.cultivated_uncertain + lc.called)
    lc["any_lof"] = lc.lof > 0

    def prevalence(d, by):
        g = d.groupby(by).agg(genes=("unit", "size"), genes_any_cult_LoF=("any_lof", "sum"),
                              LoF_calls=("lof", "sum"), called=("called", "sum"),
                              median_len_aa=("template_len", "median"))
        g["frac_genes_any_LoF"] = (g.genes_any_cult_LoF / g.genes).round(4)
        g["LoF_per_called_call"] = (g.LoF_calls / g.called).round(5)
        return g.reset_index().rename(columns={by: "level"}).assign(grouping=by)
    prev = pd.concat([prevalence(lc, "support"), prevalence(lc, "tier"), prevalence(lc, "rice_syntenic")])
    # length-decile stratified
    lc["len_decile"] = pd.qcut(lc.template_len, 10, labels=False, duplicates="drop")
    strat = lc.groupby(["len_decile", "support"]).agg(genes=("unit", "size"), frac_any=("any_lof", "mean"),
                                                       rate=("lof", "sum"), called=("called", "sum")).reset_index()
    strat["LoF_per_called"] = strat.rate / strat.called
    strat.to_csv(os.path.join(od, "item4_prevalence_by_length_decile.tsv"), sep="\t", index=False)
    prev.to_csv(os.path.join(od, "item4_prevalence_by_support.tsv"), sep="\t", index=False)

    # ---- assembly-level data for quality control ----
    a = read_tsv(rpath(results, "assembly_calls.tsv.gz"),
                 usecols=["unit", "gene", "role", "call_scope", "assembly", "taxon_group", "status", "error_prone",
                          "single_assembly_unobserved_in_panel", "event_ids", "lesion_type", "flags",
                          "insertion_full_length_orf"],
                 required=["unit", "assembly", "status"], item=ITEM)
    a = a[(a.call_scope == LOF_SCOPE) & (a.role == "primary") & (a.taxon_group == CULT) & a.status.isin(["intact", "LoF"])]
    ep = read_tsv(rpath(results, "supp_error_prone_assemblies.tsv"), item=ITEM).set_index("assembly")
    cult_asm = ep[ep.taxon_group == CULT]
    good = cult_asm[(cult_asm.error_prone.astype(int) == 0)]
    thr = good.census_frameshift_rate.median()
    hq = set(good[good.census_frameshift_rate <= thr].index)
    rows.append(("qc", "high_quality_assemblies(non-error-prone, census frameshift rate <= median of non-error-prone)", len(hq), f"threshold {thr:.4f}"))

    def gene_counts(sub):
        g = sub.groupby("unit").agg(lof=("status", lambda s: (s == "LoF").sum()), called=("status", "size"))
        return g
    fits = []
    base = lc.set_index("unit")
    for lab, sub in [("all_cultivated", None),
                     ("high_quality_assemblies_only", a[a.assembly.isin(hq)]),
                     ("second_headline_calls_only", a[~((a.status == "LoF") & (pd.to_numeric(a.single_assembly_unobserved_in_panel, errors="coerce").fillna(0) == 1))])]:
        d = base.copy()
        if sub is not None:
            gc = gene_counts(sub)
            d["lof"] = gc.lof.reindex(d.index).fillna(0)
            d["called"] = gc.called.reindex(d.index).fillna(0)
        fits += glm(d.reset_index(), lab)
        if sub is not None:
            p = d.reset_index().assign(any_lof=lambda x: x.lof > 0)
            pv = prevalence(p, "support")
            pv["subset"] = lab
            pv.to_csv(os.path.join(od, f"item4_prevalence_by_support_{lab}.tsv"), sep="\t", index=False)
    pd.DataFrame(fits).to_csv(os.path.join(od, "item4_glm_support.tsv"), sep="\t", index=False)

    # per-assembly paired comparison
    a2 = a.merge(lc[["unit", "support"]], on="unit")
    pa = a2.groupby(["assembly", "support"]).status.apply(lambda s: (s == "LoF").mean()).unstack()
    pa["error_prone"] = pa.index.map(ep["error_prone"])
    pa["census_frameshift_rate"] = pa.index.map(ep["census_frameshift_rate"])
    pa.to_csv(os.path.join(od, "item4_per_assembly_LoF_rate_by_support.tsv"), sep="\t")
    for lo in ["0-2", "3-4", "5-6"]:
        for lab, d in [("all", pa), ("non_error_prone", pa[pa.error_prone.astype(float) == 0]), ("high_quality", pa[pa.index.isin(hq)])]:
            dd = d[[lo, "7"]].dropna()
            if len(dd) >= 5:
                st = wilcoxon(dd[lo], dd["7"])
                rows.append(("per_assembly_paired", f"{lab}:support_{lo}_vs_7",
                             f"n={len(dd)}; median_ratio={np.median(dd[lo] / dd['7']):.3f}; frac_assemblies_higher={(dd[lo] > dd['7']).mean():.3f}; wilcoxon_p={st.pvalue:.3g}",
                             "LoF calls / called rows within each cultivated assembly"))

    # ---- well-supported LoF alleles in conserved syntenic genes ----
    e = read_tsv(rpath(results, "events.tsv.gz"),
                 usecols=["event_id", "unit", "gene", "call_scope", "b_class", "molecular_operation", "ref_nt", "alt_nt",
                          "n_carriers", "n_carriers_nonprone", "carriers", "flags", "homopolymer_status", "hp_long",
                          "panel_supported", "panel_n_line_ALT", "q_aa", "frac_protein_after"],
                 required=["event_id", "unit"], item=ITEM)
    e = e[e.call_scope == LOF_SCOPE]
    lofrows = a[a.status == "LoF"].copy()
    lofrows["ev"] = lofrows.event_ids.map(lambda s: sorted(set(split_ids(s))))
    ex = lofrows.explode("ev")
    rr = rescue_only_rows(results, ITEM)
    rset = set(zip(rr.unit, rr.assembly)) if rr is not None else set()
    ex["c1_rescue_row"] = [(u, x) in rset for u, x in zip(ex.unit, ex.assembly)]
    carr = ex.groupby("ev").agg(
                                n_cult_LoF_rows_C1_rescue=("c1_rescue_row", "sum"),n_cult_LoF_carriers=("assembly", "nunique"),
                                n_cult_LoF_carriers_nonprone=("error_prone", lambda s: int((pd.to_numeric(s, errors="coerce") == 0).sum())),
                                insertion_full_length_orf_any=("insertion_full_length_orf", lambda s: int((pd.to_numeric(s, errors="coerce") == 1).any())))
    ap = read_tsv(rpath(results, "assay_panel.tsv"),
                  usecols=["assay_id", "member_event_ids", "supported", "concordance_ok", "concordance_status",
                           "asm_carrier_called_carrier", "asm_carrier_called_noncarrier", "n_line_ALT", "n_strict_carriers"],
                  required=["member_event_ids", "supported"], item=ITEM)
    ap["members"] = ap.member_event_ids.map(lambda s: json.loads(s) if isinstance(s, str) and s.startswith("[") else [])
    apx = ap.explode("members")
    apx["confirmed_by_own_line"] = (apx.supported == 1) & (pd.to_numeric(apx.asm_carrier_called_carrier, errors="coerce") > 0) & \
                                   (pd.to_numeric(apx.asm_carrier_called_noncarrier, errors="coerce").fillna(0) == 0)
    conf = apx.groupby("members").agg(own_line_confirmed=("confirmed_by_own_line", "any"),
                                      own_line_carrier_ALT=("asm_carrier_called_carrier", "max"),
                                      own_line_carrier_REF=("asm_carrier_called_noncarrier", "max"),
                                      panel_lines_ALT=("n_line_ALT", "max"))
    w = e.merge(carr, left_on="event_id", right_index=True, how="inner").merge(conf, left_on="event_id", right_index=True, how="left")
    w["tier"] = w.gene.map(gsi["tier"])
    w["nsp"] = w.gene.map(gsi["n_species_intact_syntenic_nonrice"])
    w["a_status"] = w.unit.map(lc.set_index("unit")["a_status"])
    w["A_ortholog_set_flag"] = w.unit.map(lc.set_index("unit")["A_ortholog_set_flag"]) if "A_ortholog_set_flag" in lc else np.nan
    flags = w["flags"].fillna("")
    filt = ((w.tier == "conserved") & (w.nsp >= 5) & (w.a_status == "matches") & w.A_ortholog_set_flag.isna()
            & (w.n_cult_LoF_carriers_nonprone >= 2) & (w.own_line_confirmed == True)
            & ~flags.str.contains("homopolymer") & ~flags.str.contains("error_prone_origin_only")
            & ~w.gene.between(*KAFIRIN_ARRAY))
    ws = w[filt].copy()
    fdb = FuncDB()
    ws["sorghum_function"] = ws.gene.map(lambda g: (fdb.rec("sb", g) or [None] * 4)[3])
    ws["maize_syntenic"] = ws.gene.map(lambda g: ",".join(ortholog_ids(gsi.loc[g].to_dict(), "Zmays")) if g in gsi.index else "")
    ws["maize_names"] = ws.maize_syntenic.map(lambda s: ";".join(((fdb.rec("zm", z) or [None, ""])[1] or "") for z in s.split(",") if z))
    ws["depends_only_on_C1_rescue"] = ws.n_cult_LoF_rows_C1_rescue >= ws.n_cult_LoF_carriers
    ws = ws.sort_values(["n_cult_LoF_carriers_nonprone", "nsp"], ascending=False)
    cols = ["event_id", "gene", "b_class", "molecular_operation", "ref_nt", "alt_nt", "q_aa", "frac_protein_after",
            "n_cult_LoF_carriers", "n_cult_LoF_carriers_nonprone", "n_cult_LoF_rows_C1_rescue", "depends_only_on_C1_rescue",
            "insertion_full_length_orf_any", "panel_lines_ALT",
            "own_line_carrier_ALT", "own_line_carrier_REF", "tier", "nsp", "maize_syntenic", "maize_names", "sorghum_function"]
    ws[[c for c in cols if c in ws.columns]].to_csv(os.path.join(od, "item4_well_supported_LoF_conserved_genes.tsv"), sep="\t", index=False)
    rows += [("well_supported", "events", len(ws), "conserved tier, >=5 intact syntenic species, A matches, no ortholog_set_flag, "
              ">=2 non-error-prone cultivated LoF carriers, own-line confirmed at a supported assay with no own-line contradiction, "
              "no homopolymer / error-prone-origin flag, outside the chr5 kafirin array"),
             ("well_supported", "genes", ws.gene.nunique(), ""),
             ("well_supported", "genes_excluding_insertion_full_length_orf_events",
              ws[ws.insertion_full_length_orf_any == 0].gene.nunique(), "insertions >=50 bp leaving a full-length ORF are a flagged class"),
             ("well_supported", "events_depending_only_on_C1_hp_ep_rescue_rows", int(ws.depends_only_on_C1_rescue.sum()),
              "accepted C1 issue (C-17): all cultivated LoF rows citing the event went intact->LoF by an hp/ep rescue"),
             ("well_supported", "events_with_any_C1_rescue_row", int((ws.n_cult_LoF_rows_C1_rescue > 0).sum()), ""),
             ("well_supported", "events_by_b_class", ws.b_class.value_counts().to_dict(), "")]
    write_kv(os.path.join(od, "item4_summary.tsv"), rows)
    write_notes(od, ITEM)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
