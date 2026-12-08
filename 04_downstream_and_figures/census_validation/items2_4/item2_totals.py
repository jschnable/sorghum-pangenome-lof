#!/usr/bin/env python3
"""Item 2: totals, lesion-type frequencies and error rates, and short-read-hard lesion classes.

Usage: item2_totals.py RESULTS_DIR OUT_DIR

Scope (census owner, 2026-10-26): call_scope == lof_calls and role == primary. shared_model_flagged
and the other scopes are reported separately, never in the headline. Cultivated (101 assemblies)
is the main number; wild/weedy bicolor (6) and S. purpureosericeum PI536008 (1) are shown apart.

Outputs (OUT_DIR/item2/):
  item2_totals.tsv                    headline and second-headline counts, cultivated first
  item2_genes_multi_lesion.tsv        per-unit counts of distinct LoF events / independent clusters
  item2_lesion_type_frequency.tsv     per lesion type: LoF calls, genes, events (cultivated)
  item2_error_rates_by_lesion.tsv     from supp_reseq_confirmation_by_lesion.tsv (+ slot for signed-off estimates)
  item2_error_rates_check.tsv         recomputed from the by-assembly table, mismatched pairs excluded
  item2_shortread_hard.tsv            fraction of LoF events / calls / genes in short-read-hard classes
  item2_shortread_visibility.tsv      k-mer usability per lesion class and second-headline drop reasons
  item2_event_classes.tsv.gz          per LoF event: sr_class (input to item2_vcf_overlap.py)
"""
import os
import sys
from collections import Counter, defaultdict

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import (CULT, LOF_SCOPE, PURP, WILD, banner, mismatched_pairs, note, read_tsv,
                    rpath, split_ids, write_kv, write_notes)

ITEM = "item2"
LESION_TYPES = ["frameshift", "stop_gained", "splice_site", "start_lost", "exon_deletion",
                "insertion_ge50", "gene_absent"]
SR_HARD = ["gene_absent", "exon_deletion", "insertion_ge50", "deletion_ge50",
           "complex_replacement", "homopolymer_indel"]


def classify_event(r):
    """Short-read accessibility class of one exact event (forward-strand donor coordinates)."""
    b = r["b_class"]
    op = r["molecular_operation"]
    rn = int(r["ref_nt"]) if pd.notna(r["ref_nt"]) else 0
    an = int(r["alt_nt"]) if pd.notna(r["alt_nt"]) else 0
    if b == "gene_absent" or op == "gene_absent":
        return "gene_absent"
    if b == "exon_deletion":
        return "exon_deletion"
    if b == "insertion_ge50" or (op == "insertion" and an - rn >= 50):
        return "insertion_ge50"
    if op == "deletion" and rn - an >= 50:
        return "deletion_ge50"
    if op == "replacement" and max(rn, an) >= 2:
        # multi-base substitution/indel combination (MNV or block replacement)
        if max(rn, an) >= 50:
            return "complex_replacement"
        return "complex_replacement" if abs(rn - an) != 0 or max(rn, an) > 2 else "small_variant"
    fl = str(r.get("flags", "")).split(",")
    if op in ("insertion", "deletion") and abs(an - rn) <= 3 and "homopolymer" in fl:
        # census rule (b_events.hp_indel): <=3 identical bases in a run >= 5 on the donor; flag 'homopolymer'
        return "homopolymer_indel"
    return "small_variant"


def main(results, out):
    od = os.path.join(out, ITEM)
    os.makedirs(od, exist_ok=True)
    mism, mapping = mismatched_pairs(results)

    # ---------------- assembly calls ----------------
    want = ["unit", "gene", "role", "call_scope", "assembly", "taxon_group", "status", "lesion_type",
            "event_ids", "error_prone", "single_assembly_unobserved_in_panel",
            "single_assembly_unobserved_reason", "suspicious_no_event", "rare_absence",
            "insertion_full_length_orf", "homopolymer_indel_panel_supported", "assembly_gap_in_edit",
            "error_prone_indel_panel_supported", "intact_paralog_in_locus", "downstream_met_keeps_ge70"]
    a = read_tsv(rpath(results, "assembly_calls.tsv.gz"), usecols=want,
                 required=["unit", "role", "call_scope", "assembly", "taxon_group", "status",
                           "lesion_type", "event_ids"], item=ITEM)
    taxa = a.groupby("taxon_group")["assembly"].nunique().to_dict()
    lc = a[(a.call_scope == LOF_SCOPE) & (a.role == "primary")]
    lof = lc[lc.status == "LoF"].copy()
    lof["ev"] = lof["event_ids"].map(lambda s: sorted(set(split_ids(s))))
    if "single_assembly_unobserved_in_panel" in lof:
        lof["drop2"] = lof["single_assembly_unobserved_in_panel"].fillna(0).astype(int) == 1
    else:
        lof["drop2"] = False
        note(ITEM, "missing_column", "no single_assembly_unobserved_in_panel: second headline not computed")

    rows = [("info", "status", banner(), ""),
            ("info", "assemblies_by_taxon_group", str(taxa), "assemblies with >=1 row"),
            ("info", "units_tested_lof_calls_primary", lc.unit.nunique(), "units in call_scope lof_calls, role primary")]
    for grp in [CULT, WILD, PURP]:
        g = lof[lof.taxon_group == grp]
        g2 = g[~g.drop2]
        rows += [
            (grp, "genes_with_>=1_LoF", g.unit.nunique(), "headline: units with >=1 LoF assembly call in this group"),
            (grp, "LoF_assembly_calls", len(g), "headline"),
            (grp, "second:genes_with_>=1_LoF", g2.unit.nunique(),
             "alleles carried by >=2 assemblies or observed in the panel (NOT 'panel-supported')"),
            (grp, "second:LoF_assembly_calls", len(g2), "same, assembly calls"),
            (grp, "called_rows(intact+LoF)", int(((lc.taxon_group == grp) & lc.status.isin(["intact", "LoF"])).sum()), ""),
        ]
    allg = lof
    rows += [("all_108", "genes_with_>=1_LoF", allg.unit.nunique(), "any taxon group (context only)"),
             ("all_108", "LoF_assembly_calls", len(allg), "")]
    cult_only = set(lof[lof.taxon_group == CULT].unit)
    wild_only = set(lof[lof.taxon_group == WILD].unit) - cult_only - set(lof[lof.taxon_group == PURP].unit)
    rows += [(WILD, "genes_LoF_only_in_wild_weedy", len(wild_only), "LoF in wild/weedy bicolor, no cultivated or PI536008 LoF")]

    # cross-check with summary_counts.tsv
    sc = read_tsv(rpath(results, "summary_counts.tsv"), item=ITEM)
    scd = {(r.section, r.key): r.value for r in sc.itertuples()}
    def sc_get(must, suffix):
        ks = [k for k in scd if k[0] == LOF_SCOPE and k[1].endswith(suffix) and all(m in k[1] for m in must)
              and (("second_headline" in k[1]) == ("second_headline" in must))]
        return (ks[0][1], scd[ks[0]]) if ks else (suffix, None)
    for must, suffix, mine in [
            ((), "units_with_>=1_LoF_assembly", lof.unit.nunique()),
            ((), "units_with_>=1_cultivated_LoF", lof[lof.taxon_group == CULT].unit.nunique()),
            ((), "assembly_calls_cultivated_LoF", int((lof.taxon_group == CULT).sum())),
            (("second_headline",), ":units_with_>=1_LoF_assembly", lof[~lof.drop2].unit.nunique()),
            (("second_headline",), ":units_with_>=1_cultivated_LoF", lof[(lof.taxon_group == CULT) & ~lof.drop2].unit.nunique()),
            (("second_headline",), ":LoF_assembly_calls_cultivated", int(((lof.taxon_group == CULT) & ~lof.drop2).sum()))]:
        key, theirs = sc_get(must, suffix)
        rows.append(("crosscheck_summary_counts", key, f"mine={mine};summary_counts={theirs}",
                     "recomputed from assembly_calls (lof_calls, role primary) vs summary_counts.tsv"))
        if theirs is not None and str(mine) != str(theirs):
            note(ITEM, "count_mismatch", f"{key}: recomputed {mine} vs summary_counts {theirs}")
    for k in [k for k in scd if k[0] == LOF_SCOPE and "LoF_calls_dropped" in k[1]]:
        rows.append(("summary_counts", k[1], scd[k], "copied from summary_counts.tsv (lof_calls)"))
    for k in [k for k in scd if k[0] == "LoF_alleles_detected_from_assemblies_but_not_genotypable_in_panel" and k[1].startswith(LOF_SCOPE)]:
        rows.append(("summary_counts", k[1], scd[k], "LoF alleles with no supported panel assay (copied)"))
    for k in [k for k in scd if k[0] == LOF_SCOPE and (k[1].startswith("units_fixed_in_cultivated") or
                                                      k[1].startswith("units_no_intact_cultivated_allele_observed") or
                                                      k[1].startswith("units_set_aside"))]:
        rows.append(("summary_counts", k[1], scd[k], "copied from summary_counts.tsv (lof_calls)"))
    for flag in ["suspicious_no_event", "rare_absence", "insertion_full_length_orf", "homopolymer_indel_panel_supported",
                 "error_prone_indel_panel_supported", "intact_paralog_in_locus", "downstream_met_keeps_ge70"]:
        if flag in lof:
            v = lof[flag].fillna("").astype(str).map(lambda x: x not in ("", "0", "0.0", "nan"))
            rows.append((CULT, f"LoF_calls_flag:{flag}", int((v & (lof.taxon_group == CULT)).sum()), "flagged, kept LoF"))
    write_kv(os.path.join(od, "item2_totals.tsv"), rows)

    # ---------------- events ----------------
    e = read_tsv(rpath(results, "events.tsv.gz"),
                 usecols=["event_id", "unit", "call_scope", "b_class", "lof_class", "molecular_operation",
                          "ref_nt", "alt_nt", "hp_long", "homopolymer_status", "flags", "n_carriers",
                          "n_carriers_nonprone", "donor", "chr", "pos0", "ref", "alt", "panel_supported",
                          "panel_n_line_ALT", "panel_assays", "carriers", "component_id", "lesion_id"],
                 required=["event_id", "b_class", "lof_class", "molecular_operation"], item=ITEM)
    e = e[e.call_scope == LOF_SCOPE]
    e["sr_class"] = e.apply(classify_event, axis=1)
    ev = e.set_index("event_id")
    known = set(e.event_id)
    # Causal events of a LoF call = every event it cites. events.lof_class is NOT used as a filter:
    # gene_absent events and the events behind many frameshift/start/stop/exon-deletion lesions carry
    # lof_class 0 (stop_lost_by_frameshift, exon_intron_boundary_unresolved, splice_site_not_rule_supported).
    lofev_cls1 = set(e.loc[e.lof_class == 1, "event_id"])
    lof["lofev"] = lof["ev"].map(lambda L: [x for x in L if x in known])
    n_cls0 = int(lof["lofev"].map(lambda L: len(L) > 0 and not any(x in lofev_cls1 for x in L)).sum())
    if n_cls0:
        note(ITEM, "lof_class_zero_events", f"{n_cls0} lof_calls LoF rows cite only events with lof_class 0 "
             "(incl. all gene_absent); lof_class cannot be used to select causal events")
    n_noev = int((lof.lofev.str.len() == 0).sum())
    n_unknown = int(lof["ev"].map(lambda L: any(x not in known for x in L)).sum())
    if n_noev:
        note(ITEM, "lof_call_without_event", f"{n_noev} lof_calls LoF rows cite no event present in events.tsv.gz")
    if n_unknown:
        note(ITEM, "dangling_event_ids", f"{n_unknown} lof_calls LoF rows cite event_ids absent from events.tsv.gz")

    # ---------------- genes with >=2 lesions (cultivated) ----------------
    cl = lof[lof.taxon_group == CULT]
    recs = []
    for unit, g in cl.groupby("unit"):
        evs = set()
        alleles = set()
        # union-find over events co-occurring in one call = one allele lineage
        parent = {}

        def find(x):
            while parent.setdefault(x, x) != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        for L, d2 in zip(g.lofev, g.drop2):
            if not L:
                continue
            evs.update(L)
            alleles.add(tuple(L))
            for x in L[1:]:
                parent[find(x)] = find(L[0])
            for x in L:
                find(x)
        clusters = {find(x) for x in evs}
        g2 = g[~g.drop2]
        evs2 = set(x for L in g2.lofev for x in L)
        recs.append({"unit": unit, "n_cultivated_LoF_calls": len(g),
                     "n_distinct_LoF_events": len(evs), "n_distinct_event_sets(alleles)": len(alleles),
                     "n_independent_clusters": len(clusters),
                     "second:n_distinct_LoF_events": len(evs2),
                     "lesion_classes": ",".join(sorted({ev.at[x, "b_class"] for x in evs}))})
    mg = pd.DataFrame(recs)
    mg.to_csv(os.path.join(od, "item2_genes_multi_lesion.tsv"), sep="\t", index=False)
    rows2 = [("info", "status", banner(), "")]
    for col, d in [("n_distinct_LoF_events", "distinct event_id per unit cited by cultivated LoF calls (census owner's definition)"),
                   ("n_distinct_event_sets(alleles)", "distinct LoF event sets (allele haplotypes)"),
                   ("n_independent_clusters", "events linked when they co-occur in one call; most conservative"),
                   ("second:n_distinct_LoF_events", "distinct events after dropping second-headline rows")]:
        for k in [1, 2, 3, 5]:
            rows2.append((CULT, f"genes_with_>={k}:{col}", int((mg[col] >= k).sum()), d))
    with open(os.path.join(od, "item2_totals.tsv"), "a") as fh:
        for r in rows2[1:]:
            fh.write("\t".join(map(str, r)) + "\n")

    # ---------------- lesion types ----------------
    fr = []
    cl_lt = cl["lesion_type"].fillna("").str.split(",")
    for t in LESION_TYPES:
        has = cl_lt.map(lambda L: t in L)
        only = cl_lt.map(lambda L: set(L) == {t})
        evt = e[(e.b_class == t) & e.event_id.isin(set(x for L in cl.lofev for x in L))]
        fr.append({"lesion_type": t,
                   "cultivated_LoF_calls_with_type": int(has.sum()),
                   "frac_of_cultivated_LoF_calls": round(has.mean(), 4),
                   "cultivated_LoF_calls_type_only": int(only.sum()),
                   "genes_with_type": cl.loc[has, "unit"].nunique(),
                   "events_with_this_b_class(cited_by_cultivated_LoF)": len(evt)})
    fr.append({"lesion_type": "ALL", "cultivated_LoF_calls_with_type": len(cl), "frac_of_cultivated_LoF_calls": 1.0,
               "cultivated_LoF_calls_type_only": np.nan, "genes_with_type": cl.unit.nunique(),
               "events_with_this_b_class(cited_by_cultivated_LoF)": len(set(x for L in cl.lofev for x in L))})
    pd.DataFrame(fr).to_csv(os.path.join(od, "item2_lesion_type_frequency.tsv"), sep="\t", index=False)

    # ---------------- error rates ----------------
    bl = read_tsv(rpath(results, "supp_reseq_confirmation_by_lesion.tsv"), item=ITEM)
    bcol = "lesion_b_class" if "lesion_b_class" in bl else "event_b_class"
    bl = bl.rename(columns={bcol: "b_class_row"})
    classes = [c[:-len("_n_tested")] for c in bl.columns if c.endswith("_n_tested")]
    if "single_site" not in classes:
        note(ITEM, "missing_class", "supp_reseq_confirmation_by_lesion.tsv has no single_site class yet; "
             "private-allele error rate falls back to single_ (event-ID) class, which the paper notes say not to quote")
    if "n_assembly_pairs" in bl and set(bl["n_assembly_pairs"].dropna().astype(int)) != {62}:
        note(ITEM, "pairs", f"n_assembly_pairs = {sorted(set(bl['n_assembly_pairs']))}, expected 62")
    er = []
    for _, r in bl.iterrows():
        for c in classes:
            conf, con = r.get(f"{c}_n_confirmed", np.nan), r.get(f"{c}_n_contradicted", np.nan)
            tested = r.get(f"{c}_n_tested", np.nan)
            nok = r.get(f"{c}_n_no_usable_kmers", 0)
            noa = r.get(f"{c}_n_no_assay", 0)
            denom = conf + con
            usable_frac = r.get(f"{c}_usable_assay_fraction",
                                tested / (tested + nok + noa) if (tested + nok + noa) > 0 else np.nan)
            er.append({"b_class": r["b_class_row"], "carrier_class": c,
                       "n_confirmed": conf, "n_contradicted": con, "n_tested": tested,
                       "n_no_usable_kmers": nok, "n_no_assay": noa,
                       "confirmed_rate": round(conf / denom, 4) if denom > 0 else np.nan,
                       "contradicted_rate(error_rate_proxy)": round(con / denom, 4) if denom > 0 else np.nan,
                       "usable_assay_fraction": round(usable_frac, 4) if pd.notna(usable_frac) else np.nan,
                       "final_false_LoF_estimate(signed_off)": round(con / denom, 4) if denom > 0 else np.nan})
    pd.DataFrame(er).to_csv(os.path.join(od, "item2_error_rates_by_lesion.tsv"), sep="\t", index=False)

    ba = read_tsv(rpath(results, "supp_reseq_confirmation_by_assembly.tsv"), item=ITEM)
    keep = ba[(~ba.assembly.isin(mism)) & (ba.get("pair_status", "matched") == "matched")]
    leak = ba[ba.assembly.isin(mism) & (ba.get("pair_status", "") == "matched")]
    if len(leak):
        note(ITEM, "mismatched_pair_used", f"mismatched pairs marked matched in by_assembly: {list(leak.assembly)}")
    chk = []
    for c in classes:
        conf, con = keep[f"{c}_n_confirmed"].sum(), keep[f"{c}_n_contradicted"].sum()
        allrow = bl[bl.b_class_row == "all"]
        chk.append({"carrier_class": c, "n_pairs_used": len(keep), "sum_confirmed": int(conf),
                    "sum_contradicted": int(con), "confirmed_rate": round(conf / (conf + con), 4) if conf + con else np.nan,
                    "by_lesion_all_confirmed": int(allrow[f"{c}_n_confirmed"].iloc[0]) if len(allrow) else np.nan,
                    "by_lesion_all_contradicted": int(allrow[f"{c}_n_contradicted"].iloc[0]) if len(allrow) else np.nan})
        if len(allrow) and (int(allrow[f"{c}_n_confirmed"].iloc[0]) != conf or int(allrow[f"{c}_n_contradicted"].iloc[0]) != con):
            note(ITEM, "table_inconsistency", f"{c}: by_assembly sums (matched pairs) {conf}/{con} != by_lesion 'all' row")
    # per-assembly spread (matched, non-error-prone vs error-prone) for the single class
    for c in classes:
        k = keep.copy()
        d = k[f"{c}_n_confirmed"] + k[f"{c}_n_contradicted"]
        k = k[d > 0]
        rate = k[f"{c}_n_confirmed"] / (k[f"{c}_n_confirmed"] + k[f"{c}_n_contradicted"])
        chk.append({"carrier_class": f"{c}:per_assembly_confirmed_rate_median[IQR]",
                    "n_pairs_used": len(k), "confirmed_rate": f"{rate.median():.3f} [{rate.quantile(.25):.3f}-{rate.quantile(.75):.3f}]" if len(k) else ""})
    pd.DataFrame(chk).to_csv(os.path.join(od, "item2_error_rates_check.tsv"), sep="\t", index=False)

    # ---------------- short-read-hard classes ----------------
    cult_ev = set(x for L in cl.lofev for x in L)
    ec = e[e.event_id.isin(cult_ev)].copy()
    # carriers among cultivated LoF calls
    carr = Counter(x for L in cl.lofev for x in L)
    ec["n_cultivated_LoF_carriers"] = ec.event_id.map(carr)
    ec["sr_hard"] = ec.sr_class.isin(SR_HARD)
    ec.to_csv(os.path.join(od, "item2_event_classes.tsv.gz"), sep="\t", index=False,
              columns=[c for c in ["event_id", "unit", "b_class", "molecular_operation", "ref_nt", "alt_nt",
                                   "hp_long", "sr_class", "sr_hard", "n_carriers", "n_carriers_nonprone",
                                   "n_cultivated_LoF_carriers", "donor", "chr", "pos0", "ref", "alt",
                                   "panel_supported", "panel_n_line_ALT", "carriers", "lesion_id", "flags"] if c in ec.columns])
    srow = []
    tot_e, tot_c = len(ec), ec.n_cultivated_LoF_carriers.sum()
    for k in SR_HARD + ["small_variant"]:
        s = ec[ec.sr_class == k]
        srow.append({"sr_class": k, "short_read_hard": k in SR_HARD, "LoF_events": len(s),
                     "frac_events": round(len(s) / tot_e, 4),
                     "event_x_cultivated_carrier_pairs": int(s.n_cultivated_LoF_carriers.sum()),
                     "frac_pairs": round(s.n_cultivated_LoF_carriers.sum() / tot_c, 4),
                     "genes": s.unit.nunique()})
    # call-level: a call is short-read-accessible if >=1 of its LoF events is a small_variant
    smallset = set(ec.loc[ec.sr_class == "small_variant", "event_id"])
    acc = cl.lofev.map(lambda L: any(x in smallset for x in L))
    noev = cl.lofev.str.len() == 0
    gene_acc = cl.assign(acc=acc).groupby("unit")["acc"].any()
    srow += [{"sr_class": "CALLS:all_LoF_events_short_read_hard", "short_read_hard": True,
              "LoF_events": np.nan, "frac_events": np.nan,
              "event_x_cultivated_carrier_pairs": int((~acc & ~noev).sum()),
              "frac_pairs": round((~acc & ~noev).sum() / len(cl), 4), "genes": np.nan},
             {"sr_class": "GENES:no_short_read_accessible_LoF_allele", "short_read_hard": True,
              "LoF_events": np.nan, "frac_events": np.nan, "event_x_cultivated_carrier_pairs": np.nan,
              "frac_pairs": round((~gene_acc).mean(), 4), "genes": int((~gene_acc).sum())}]
    pd.DataFrame(srow).to_csv(os.path.join(od, "item2_shortread_hard.tsv"), sep="\t", index=False)

    # visibility in the k-mer panel per b_class (from the confirmation table) + drop reasons
    vis = []
    for _, r in bl.iterrows():
        for c in classes:
            t, nk, na = r.get(f"{c}_n_tested", 0), r.get(f"{c}_n_no_usable_kmers", 0), r.get(f"{c}_n_no_assay", 0)
            tot = t + nk + na
            vis.append({"b_class": r["b_class_row"], "carrier_class": c, "pairs": tot,
                        "frac_no_usable_kmers": round(nk / tot, 4) if tot else np.nan,
                        "frac_no_assay": round(na / tot, 4) if tot else np.nan})
    pd.DataFrame(vis).to_csv(os.path.join(od, "item2_shortread_visibility.tsv"), sep="\t", index=False)

    # ---------------- per-lesion false-LoF estimates (r4 reviews; approximate for C1) ----------------
    pd.DataFrame(R4_FALSE_LOF, columns=["lesion_type", "claude_r4_own_line_estimate[95%CI]", "grok_r4_estimate",
                                        "note"]).to_csv(os.path.join(od, "item2_false_LoF_estimates_r4_reviews.tsv"),
                                                        sep="\t", index=False)

    # ---------------- lesion (site) level: independent alleles ----------------
    lp = os.path.join(results, "lesions.tsv.gz")
    if os.path.exists(lp) and "lesion_id" in e.columns:
        lesion_level(results, od, lof, e, sr_by_event=dict(zip(e.event_id, e.sr_class)))
    else:
        note(ITEM, "no_lesions_table", "lesions.tsv.gz or events.lesion_id missing: lesion-level counts skipped")
    write_notes(od, ITEM)


# Per-lesion false-LoF estimates from the r4 results reviews (lof_census_v6B/reviews/review_B_results4_claude.md Q4 and
# review_B_results4_grok.md 'Estimated false LoF by lesion type'). They were made on r4, not C1: approximate for C1.
R4_FALSE_LOF = [
    ("frameshift", "5.5% [4.9-6.2]", "~3% (2-5%)", ""),
    ("stop_gained", "3.2% [2.6-4.0]", "~1% (0.5-3%)", ""),
    ("insertion_ge50", "5.3% [4.3-6.5]", "~5% sequence-false", "plus 6,750 flagged full-length-ORF insertions kept LoF by rule"),
    ("splice_site", "5.5% [2.8-10.2]", "~4% (2-8%)", ""),
    ("exon_deletion", "4.4% [1.6-11.5]", "~8% (4-15%)", "incl. flagged paralog unit 001G160700"),
    ("gene_absent", "21.7% [14.7-29.1]", "~12% (9-16%)", "private absences ~56% false; one-sided absence assay"),
    ("start_lost", "0.3% [0-7.3]", "~10% (5-15%)", "incl. 69 full-ORF B-86 rows"),
    ("all_non_EP_rows", "4.9% [4.4-5.5]", "~3% (2-5%)", ""),
    ("EP_rescue_rows", "~60-85% false", "", "error-prone-only rescues; C1 keeps the hp/ep rescue class (C-17)"),
    ("HEADLINE_all_rows", "~7% (~5% outside rescues)", "~3% sequence-false (+ flagged classes)",
     "APPROXIMATE FOR C1: estimates from the r4 reviews"),
]


def lesion_level(results, od, lof, e, sr_by_event):
    """Independent LoF alleles at the lesion (site) level (B-results-94). Two LoF lesions of a unit are
    independent when no assembly carries both (carriers = union of member-event carriers, lesions.tsv)."""
    L = read_tsv(os.path.join(results, "lesions.tsv.gz"), item=ITEM)
    L = L[L.call_scope == LOF_SCOPE]
    ev2l = dict(zip(e.event_id, e.lesion_id))
    lof = lof.copy()
    lof["les"] = lof.ev.map(lambda X: sorted({ev2l[x] for x in X if x in ev2l and isinstance(ev2l[x], str)}))
    Li = L.set_index("lesion_id")
    is_lofcls = (Li.lof_class == 1) | (Li.b_class == "gene_absent")
    lofcls = set(Li.index[is_lofcls])
    carriers = {k: set(split_ids(v)) for k, v in Li.carriers.items()}
    # products lesion table = lesions genotyped (supported assay) in the panel
    pp = os.path.join(results, "products", "lof_lesion_table.tsv.gz")
    prod = set()
    prod_units = set()
    if os.path.exists(pp):
        P = read_tsv(pp, usecols=["lesion_id", "unit", "call_scope"], required=["lesion_id"], item=ITEM)
        P = P[P.call_scope == LOF_SCOPE]
        prod, prod_units = set(P.lesion_id), set(P.unit)
    else:
        note(ITEM, "no_products", "products/lof_lesion_table.tsv.gz missing: panel-genotyped version skipped")
    out, recs = [], []
    for taxa_lab, sub in [("all_108", lof), (CULT, lof[lof.taxon_group == CULT])]:
        per_unit = sub.groupby("unit")["les"].apply(lambda s: sorted({x for X in s for x in X if x in lofcls}))
        def n_indep(ls, carr_filter=None):
            ls = list(ls)
            for i in range(len(ls)):
                for j in range(i + 1, len(ls)):
                    a, b = carriers.get(ls[i], set()), carriers.get(ls[j], set())
                    if carr_filter is not None:
                        a, b = a & carr_filter, b & carr_filter
                    if not (a & b):
                        return True
            return False
        cf = set(sub.assembly) if taxa_lab == CULT else None
        has = per_unit[per_unit.str.len() >= 1]
        ind = has.map(lambda ls: n_indep(ls, cf))
        hasp = has.map(lambda ls: [x for x in ls if x in prod])
        hasp = hasp[hasp.index.isin(prod_units)] if prod_units else hasp.iloc[0:0]
        indp = hasp.map(lambda ls: n_indep(ls, cf) if len(ls) >= 2 else False)
        out += [(f"lesions:{taxa_lab}", "units_with_>=1_cited_LoF_lesion", len(has),
                 "LoF-class (or gene_absent) lesions cited by LoF rows, lof_calls primary"),
                (f"lesions:{taxa_lab}", "units_with_>=2_cited_LoF_lesions", int((has.str.len() >= 2).sum()), ""),
                (f"lesions:{taxa_lab}", "units_with_>=2_independent_LoF_alleles", int(ind.sum()),
                 "two distinct lesions, no assembly carrying both (carriers restricted to this group)"),
                (f"lesions:{taxa_lab}", "panel:units_in_products_lesion_table", len(hasp), "lof_calls units with >=1 panel-genotyped LoF lesion"),
                (f"lesions:{taxa_lab}", "panel:units_with_>=2_independent_alleles_both_genotyped", int(indp.sum()),
                 "both lesions in products/lof_lesion_table (supported panel assay)")]
        if taxa_lab == CULT:
            for u, ls in has.items():
                recs.append({"unit": u, "n_cited_LoF_lesions": len(ls), "independent_pair": bool(ind[u]),
                             "n_panel_genotyped_lesions": len(hasp.get(u, [])),
                             "independent_pair_both_genotyped": bool(indp.get(u, False)),
                             "lesion_classes": ",".join(sorted({Li.at[x, "b_class"] for x in ls}))})
    pd.DataFrame(recs).to_csv(os.path.join(od, "item2_genes_independent_alleles_lesion_level.tsv"), sep="\t", index=False)
    # lesion types at lesion level (cultivated LoF rows)
    cl = lof[lof.taxon_group == CULT]
    cited = {x for X in cl.les for x in X if x in lofcls}
    lt = Li.loc[sorted(cited)]
    for b, n in lt.b_class.value_counts().items():
        out.append(("lesions:cultivated_by_type", b, int(n), "cited LoF-class lesions (sites) by b_class"))
    # short-read-hard at lesion level: a lesion is hard when all its member events are hard
    mem = {k: split_ids(v) for k, v in lt.member_event_ids.items()}
    hard = {k: all(sr_by_event.get(m, "small_variant") != "small_variant" for m in ms) for k, ms in mem.items()}
    cls = {k: sr_by_event.get(ms[0], "NA") if ms else "NA" for k, ms in mem.items()}
    out.append(("lesions:cultivated", "short_read_hard_lesions", int(sum(hard.values())), f"of {len(hard)} cited LoF lesions"))
    for c, n in pd.Series(cls).value_counts().items():
        out.append(("lesions:cultivated_by_sr_class", c, int(n), "class of the first member event"))
    gene_has_easy = cl.assign(easy=cl.les.map(lambda X: any((x in hard) and not hard[x] for x in X))).groupby("unit").easy.any()
    out.append(("lesions:cultivated", "genes_with_no_short_read_accessible_LoF_lesion", int((~gene_has_easy).sum()),
                f"of {len(gene_has_easy)} genes with cultivated LoF"))
    with open(os.path.join(od, "item2_totals.tsv"), "a") as fh:
        for r in out:
            fh.write("\t".join(map(str, r)) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
