#!/usr/bin/env python3
"""Item 2 complement: for each LoF event cited by cultivated LoF calls, is there a matching variant
in the v4 916-line short-read VCF?

Usage: item2_vcf_overlap.py RESULTS_DIR OUT_DIR
Needs OUT_DIR/item2/item2_event_classes.tsv.gz (from item2_totals.py). Env overrides: VCF, SB_FASTA.

Only events placed in BTx623 coordinates (donor == BTx623, chromosomes 1-10) can be looked up;
the others are counted as not_in_reference_coordinates. Event coordinates were checked to be
0-based forward-strand positions with forward-strand ref/alt (600/600 sampled refs match the genome).

Match tiers (best tier reported per event):
  exact            identical allele after trimming and left-normalisation
  same_length_near indel of the same direction and length within 20 bp
  large_near       event >=50 bp: VCF indel of the same direction, 0.8-1.25x the size, within 100 bp
  partial          >=1 VCF variant inside the event span (+-5 bp) but none of the above
  none             no VCF variant within the span +-5 bp
  not_representable gene_absent (no sequence allele)
Genotype check: for exact / same_length_near / large_near matches, the VCF genotype of each
carrier assembly's own panel line (matched pairs only; the 4 mismatched pairs excluded).
"""
import bisect
import os
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import banner, env, mismatched_pairs, note, read_tsv, split_ids, write_notes

ITEM = "item2_vcf"
CHROMS = [str(i) for i in range(1, 11)]
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def load_fasta(path, keep):
    seqs, cur, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line[0] == ">":
                if cur in keep:
                    seqs[cur] = "".join(buf).upper()
                cur, buf = line[1:].split()[0], []
            elif cur in keep:
                buf.append(line.strip())
    if cur in keep:
        seqs[cur] = "".join(buf).upper()
    return seqs


def trim(p, ref, alt):
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        ref, alt, p = ref[1:], alt[1:], p + 1
    return p, ref, alt


def leftnorm(seq, p, ref, alt):
    """p 0-based; pure indels shifted left through repeats. Returns a hashable key."""
    p, ref, alt = trim(p, ref, alt)
    if ref and not alt:  # deletion of seq[p:p+len]
        n = len(ref)
        while p > 0 and seq[p - 1] == seq[p + n - 1]:
            p -= 1
        return ("del", p, n)
    if alt and not ref:  # insertion before seq[p]
        ins = alt
        while p > 0 and seq[p - 1] == ins[-1]:
            ins = ins[-1] + ins[:-1]
            p -= 1
        return ("ins", p, ins)
    return ("sub", p, ref, alt)


def main(results, out):
    od = os.path.join(out, "item2")
    ec = pd.read_csv(os.path.join(od, "item2_event_classes.tsv.gz"), sep="\t", low_memory=False)
    mism, mapping = mismatched_pairs(results)
    line_of = {r.assembly: r.panel_name for r in mapping.itertuples()
               if r.status == "matched" and r.assembly not in mism and isinstance(r.panel_name, str)}

    ec["chr"] = ec["chr"].astype(str).str.replace(r"\.0$", "", regex=True)
    inref = (ec.donor == "BTx623") & ec.chr.isin(CHROMS) & ec.pos0.notna() & (ec.sr_class != "gene_absent")
    ec["vcf_tier"] = np.where(ec.sr_class == "gene_absent", "not_representable", "not_in_reference_coordinates")
    q = ec[inref].copy()
    q["pos0"] = q.pos0.astype(int)
    q["ref"] = q["ref"].fillna("").astype(str)
    q["alt"] = q["alt"].fillna("").astype(str)
    ap = os.path.join(results, "events_alleles.jsonl.gz")
    if os.path.exists(ap):  # full alleles (events.tsv.gz cuts ref/alt at 200 nt)
        import gzip as _gz
        import json as _json
        want = set(q.event_id)
        full = {}
        with _gz.open(ap, "rt") as fh:
            for line in fh:
                j = _json.loads(line)
                if j["event_id"] in want:
                    full[j["event_id"]] = (j.get("ref") or "", j.get("alt") or "")
        q["ref"] = [full.get(i, (r, a))[0] for i, r, a in zip(q.event_id, q.ref, q.alt)]
        q["alt"] = [full.get(i, (r, a))[1] for i, r, a in zip(q.event_id, q.ref, q.alt)]
    q["rn"] = q.ref_nt.fillna(0).astype(int)
    q["an"] = q.alt_nt.fillna(0).astype(int)
    seqs = load_fasta(env("SB_FASTA"), set(CHROMS))
    # sanity: ref allele matches the genome
    # Long alleles are stored truncated (~110 chars) in events.tsv.gz; those are matched by size only.
    q["full_ref"] = q.ref.str.len() == q.rn
    q["full_alt"] = q.alt.str.len() == q.an
    ntr = int((~q.full_ref | ~q.full_alt).sum())
    if ntr:
        note(ITEM, "truncated_alleles", f"{ntr} events have truncated ref/alt strings (len != ref_nt/alt_nt); "
             "matched by position and size only")
    bad = sum(1 for r in q.itertuples() if r.full_ref and r.ref and seqs[r.chr][r.pos0:r.pos0 + len(r.ref)] != r.ref)
    if bad:
        note(ITEM, "ref_mismatch", f"{bad} BTx623-donor events whose full ref does not match the BTx623 genome at pos0")

    W = 110
    tmp = tempfile.mkdtemp(prefix="vcfov_")
    reg = os.path.join(tmp, "regions.tsv")
    iv = sorted((r.chr, max(1, r.pos0 + 1 - W), r.pos0 + max(r.rn, 1) + W) for r in q.itertuples())
    merged = []
    for c, s, e in iv:
        if merged and merged[-1][0] == c and s <= merged[-1][2] + 1:
            merged[-1][2] = max(merged[-1][2], e)
        else:
            merged.append([c, s, e])
    md = pd.DataFrame(merged, columns=["c", "s", "e"])
    procs = []
    for c, d in md.groupby("c"):  # one bcftools per chromosome, in parallel
        rf = os.path.join(tmp, f"regions_{c}.tsv")
        d.to_csv(rf, sep="\t", header=False, index=False)
        cmd = (f"bcftools view -G -R {rf} {env('VCF')} -Ou | "
               f"bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/AF\\n'")
        of = os.path.join(tmp, f"sites_{c}.tsv")
        procs.append((subprocess.Popen(cmd + f" > {of}", shell=True), of))
    lines_out = []
    for pr, of in procs:
        if pr.wait():
            raise RuntimeError("bcftools failed")
        lines_out.extend(open(of).read().splitlines())
    vv = defaultdict(list)
    seen = set()
    for line in lines_out:
        c, pos, ref, alt, af = line.split("\t")
        if (c, pos, ref, alt) in seen:
            continue
        seen.add((c, pos, ref, alt))
        for a in alt.split(","):
            if a in ("*", "."):
                continue
            p0 = int(pos) - 1
            key = leftnorm(seqs[c], p0, ref, a)
            kind = key[0]
            dl = len(a) - len(ref)
            vv[c].append((p0, p0 + len(ref), key, kind, dl, ref, a, af, pos))
    for c in vv:
        vv[c].sort()
    starts = {c: [v[0] for v in vv[c]] for c in vv}

    recs = []
    for r in q.itertuples():
        seq = seqs[r.chr]
        op = r.molecular_operation
        size = r.an - r.rn
        ekeys = set()
        if (r.ref or r.alt) and r.full_ref and r.full_alt:
            if op == "insertion" and not r.ref:
                # insertion point convention: accept before pos0 or after pos0
                ekeys.add(leftnorm(seq, r.pos0, "", r.alt))
                ekeys.add(leftnorm(seq, r.pos0 + 1, "", r.alt))
            else:
                ekeys.add(leftnorm(seq, r.pos0, r.ref, r.alt))
        span_s, span_e = r.pos0, r.pos0 + max(r.rn, 1)
        lst = vv.get(r.chr, [])
        i = bisect.bisect_left(starts.get(r.chr, []), span_s - W)
        tier, hit = "none", None
        rank = {"exact": 4, "same_length_near": 3, "large_near": 2, "partial": 1, "none": 0}
        while i < len(lst) and lst[i][0] <= span_e + W:
            p0, p1, key, kind, dl, vref, valt, af, vpos = lst[i]
            i += 1
            t = "none"
            if key in ekeys:
                t = "exact"
            elif op in ("insertion", "deletion") and kind in ("ins", "del") and dl == size and dl != 0 \
                    and abs(p0 - r.pos0) <= 20:
                t = "same_length_near"
            elif abs(size) >= 50 and dl != 0 and np.sign(dl) == np.sign(size) \
                    and 0.8 <= abs(dl) / abs(size) <= 1.25 and abs(p0 - r.pos0) <= 100:
                t = "large_near"
            elif p1 >= span_s - 5 and p0 <= span_e + 5:
                t = "partial"
            if rank[t] > rank[tier]:
                tier, hit = t, (vpos, vref, valt, af)
        rec = {"event_id": r.event_id, "vcf_tier": tier,
               "vcf_pos": hit[0] if hit else "", "vcf_ref": (hit[1][:30] if hit else ""),
               "vcf_alt": (hit[2][:30] if hit else ""), "vcf_AF": hit[3] if hit else ""}
        recs.append(rec)
    m = pd.DataFrame(recs)
    ec = ec.drop(columns=["vcf_tier"]).merge(m, on="event_id", how="left")
    ec["vcf_tier"] = ec["vcf_tier"].fillna(
        pd.Series(np.where(ec.sr_class == "gene_absent", "not_representable", "not_in_reference_coordinates"), index=ec.index))

    # genotype check of carrier lines at matched variants
    good = ec[ec.vcf_tier.isin(["exact", "same_length_near", "large_near"])].copy()
    lines = sorted(set(line_of.values()))
    gt_tab = {}
    if len(good):
        pos = os.path.join(tmp, "pos.tsv")
        good[["chr", "vcf_pos"]].drop_duplicates().assign(vcf_pos=lambda d: d.vcf_pos.astype(int)) \
            .sort_values(["chr", "vcf_pos"], key=lambda s: s.astype(int) if s.name == "chr" else s) \
            .to_csv(pos, sep="\t", header=False, index=False)
        sl = os.path.join(tmp, "lines.txt")
        open(sl, "w").write("\n".join(lines) + "\n")
        cmd = (f"bcftools view -R {pos} -S {sl} {env('VCF')} -Ou | "
               f"bcftools query -H -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%GT]\\n'")
        res = subprocess.run(cmd, shell=True, capture_output=True, text=True, check=True)
        L = res.stdout.splitlines()
        hdr = [h.split("]")[-1].split(":")[0] for h in L[0].lstrip("#").split("\t")]
        for line in L[1:]:
            f = line.split("\t")
            for nm, g in zip(hdr[4:], f[4:]):
                gt_tab[(f[0], f[1], f[2][:30], f[3][:30], nm)] = g
    gcount = []
    for r in good.itertuples():
        for asm in split_ids(r.carriers):
            ln = line_of.get(asm)
            if not ln:
                continue
            g = gt_tab.get((r.chr, str(int(r.vcf_pos)), r.vcf_ref, r.vcf_alt, ln), "absent")
            cls = ("ALT" if g in ("1/1", "1|1", "0/1", "0|1", "1/0") else "REF" if g in ("0/0", "0|0")
                   else "missing" if g in ("./.", ".|.", ".") else g)
            gcount.append({"event_id": r.event_id, "assembly": asm, "line": ln, "sr_class": r.sr_class,
                           "vcf_tier": r.vcf_tier, "line_vcf_genotype": cls})
    gdf = pd.DataFrame(gcount)

    ec.to_csv(os.path.join(od, "item2_vcf_overlap_events.tsv.gz"), sep="\t", index=False)
    if len(gdf):
        gdf.to_csv(os.path.join(od, "item2_vcf_overlap_carrier_genotypes.tsv.gz"), sep="\t", index=False)

    # summaries
    ec["kmer_typed"] = pd.to_numeric(ec.panel_supported, errors="coerce").fillna(0).astype(int) == 1
    ec["panel_ALT_bin"] = pd.cut(pd.to_numeric(ec.panel_n_line_ALT, errors="coerce").fillna(0),
                                 [-1, 0, 4, 19, 99, 10000], labels=["0", "1-4", "5-19", "20-99", ">=100"])
    tiers = ["exact", "same_length_near", "large_near", "partial", "none", "not_in_reference_coordinates", "not_representable"]
    outs = []
    ec["sr_hard_x_panel_ALT_bin"] = pd.Series(np.where(ec.sr_class == "small_variant", "small_variant", "short_read_hard"), index=ec.index) \
        + "|panelALT=" + ec.panel_ALT_bin.astype(str)
    for by in ["sr_class", "b_class", "kmer_typed", "panel_ALT_bin", "sr_hard_x_panel_ALT_bin"]:
        for subset, d in [("all_events", ec), ("kmer_typed_events", ec[ec.kmer_typed])]:
            if by == "kmer_typed" and subset != "all_events":
                continue
            t = pd.crosstab(d[by], d.vcf_tier).reindex(columns=tiers, fill_value=0)
            t["n"] = t[tiers].sum(axis=1)
            lookable = t[["exact", "same_length_near", "large_near", "partial", "none"]].sum(axis=1)
            t["frac_matched(exact+same_length+large)_of_lookable"] = (
                (t.exact + t.same_length_near + t.large_near) / lookable.replace(0, np.nan)).round(4)
            t["frac_matched_of_all"] = ((t.exact + t.same_length_near + t.large_near) / t.n.replace(0, np.nan)).round(4)
            t = t.reset_index().rename(columns={by: "level"})
            t.insert(0, "grouping", by)
            t.insert(0, "subset", subset)
            outs.append(t)
    summ = pd.concat(outs)
    summ.to_csv(os.path.join(od, "item2_vcf_overlap_summary.tsv"), sep="\t", index=False)
    if len(gdf):
        gs = pd.crosstab([gdf.sr_class], gdf.line_vcf_genotype)
        gs.loc["ALL"] = gs.sum()
        gs.to_csv(os.path.join(od, "item2_vcf_overlap_carrier_genotypes_summary.tsv"), sep="\t")
    with open(os.path.join(od, "item2_vcf_overlap_README.txt"), "w") as fh:
        fh.write(banner() + "\n" + __doc__)
    write_notes(od, ITEM)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
