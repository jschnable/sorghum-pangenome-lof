"""Gene-function helpers shared by items 3 and 4: GO / Pfam annotation, enrichment, function
database records of the syntenic maize and rice orthologs, and domestication-syndrome keywords.

Rice: no rice gene-function database exists under Common_Data/GeneFunctions (checked 2026-10-26:
only Maize v2 and Sorghum v1). For rice the script reports the syntenic ortholog ID (Workflow A
v3.7 gene_support.tsv) and, when the sorghum gene's Phytozome best rice hit is that same locus, the
MSU defline from Sbicolor_730_v5.1.annotation_info.txt.
"""
import os
import re
import sqlite3
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

from common import Y1_GENE, bh, env, note

DOMESTICATION_KEYWORDS = {
    "shattering": r"shatter|abscission zone|seed dispersal|\bsh1\b|\bqsh1\b|seed shedding",
    "seed_dormancy": r"dormanc|vivipar|pre-?harvest sprouting",
    "seed_size": r"seed size|grain size|kernel size|grain weight|kernel weight|seed weight|grain length|"
                 r"grain width|seed mass|grain filling|endosperm development|kernel development|seed development",
    "grain_composition": r"starch|amylose|amylopectin|\bzeins?\b|kafirin|prolamin|storage protein|"
                         r"seed oil|oil content|protein content|\bwaxy\b|sugary|shrunken|brittle|opaque|"
                         r"granule-bound|starch synthase|branching enzyme",
    "tillering_branching": r"tiller|axillary (meristem|bud)|teosinte branched|\btb1\b|apical dominance|"
                           r"strigolactone|bud outgrowth|shoot branching|panicle branching|branch number",
    "plant_architecture": r"plant height|dwarf|internode|plant architecture|leaf angle|inflorescence architecture|"
                          r"panicle architecture|tassel architecture|ear length|brassinosteroid|gibberellin|semi-?dwarf",
    "flowering_photoperiod": r"flowering time|flowering|photoperiod|heading date|circadian|florigen|"
                             r"vernalization|\bconstans\b|day length|\bft\b|ft-like",
    "pigmentation_tannin": r"anthocyanin|flavonoid|tannin|proanthocyanidin|pigment|phlobaphene|chalcone|"
                           r"pericarp colou?r|seed colou?r|\btesta\b|seed coat|dihydroflavonol|flavanone",
    "glume": r"glume|\bhull\b|\blemma\b|\bpalea\b|spikelet|floral organ|\bbracts?\b|tunicate|\btga1\b",
}
_KW = {k: re.compile(v, re.I) for k, v in DOMESTICATION_KEYWORDS.items()}


def gene_go(annot_path, obo_path, propagate=True):
    """Gene -> set of GO terms (Phytozome annotation_info, all transcripts), propagated to ancestors
    (is_a, part_of) when an OBO is available. Returns (gene2go, go_name)."""
    a = pd.read_csv(annot_path, sep="\t", dtype=str)
    a.columns = [c.lstrip("#") for c in a.columns]
    g2 = defaultdict(set)
    for g, s in zip(a["locusName"], a["GO"]):
        if isinstance(s, str):
            g2[g].update(t for t in re.split(r"[ ,]+", s) if t.startswith("GO:"))
    names, parents, ns = {}, defaultdict(set), {}
    if obo_path and os.path.exists(obo_path):
        cur, obs = None, False
        for line in open(obo_path):
            line = line.rstrip("\n")
            if line == "[Term]":
                cur, obs = None, False
            elif line.startswith("id: GO:"):
                cur = line[4:]
            elif line.startswith("name: ") and cur:
                names[cur] = line[6:]
            elif line.startswith("namespace: ") and cur:
                ns[cur] = line[11:]
            elif line.startswith("is_a: ") and cur:
                parents[cur].add(line[6:16])
            elif line.startswith("relationship: part_of ") and cur:
                parents[cur].add(line[22:32])
        if propagate:
            memo = {}

            def anc(t):
                if t in memo:
                    return memo[t]
                memo[t] = set()
                out = {t}
                for p in parents.get(t, ()):
                    out |= anc(p)
                memo[t] = out
                return out
            for g in list(g2):
                s = set()
                for t in g2[g]:
                    s |= anc(t)
                g2[g] = s - {"GO:0008150", "GO:0003674", "GO:0005575"}
    else:
        note("funcdb", "no_obo", f"GO OBO not found at {obo_path}; GO terms not propagated")
    return g2, names, ns


def gene_pfam(annot_path):
    a = pd.read_csv(annot_path, sep="\t", dtype=str)
    a.columns = [c.lstrip("#") for c in a.columns]
    g2 = defaultdict(set)
    for g, s in zip(a["locusName"], a["Pfam"]):
        if isinstance(s, str):
            g2[g].update(t for t in re.split(r"[ ,]+", s) if t)
    return g2


def rice_deflines(annot_path):
    a = pd.read_csv(annot_path, sep="\t", dtype=str)
    a.columns = [c.lstrip("#") for c in a.columns]
    d = {}
    for g, n, dl in zip(a["locusName"], a.get("Best-hit-rice-name"), a.get("Best-hit-rice-defline")):
        if isinstance(n, str) and g not in d:
            d[g] = (n, dl if isinstance(dl, str) else "")
    return d


def enrich(test, background, g2t, names=None, ns=None, min_bg=5, min_test=2, label="GO"):
    """One-sided Fisher (over-representation), BH FDR over terms with >= min_bg background genes."""
    bg = set(background)
    test = set(test) & bg
    nt, nb = len(test), len(bg)
    counts_bg, counts_t = defaultdict(int), defaultdict(int)
    for g in bg:
        for t in g2t.get(g, ()):
            counts_bg[t] += 1
            if g in test:
                counts_t[t] += 1
    rows = []
    for t, cb in counts_bg.items():
        if cb < min_bg:
            continue
        ct = counts_t.get(t, 0)
        tab = [[ct, nt - ct], [cb - ct, nb - nt - (cb - ct)]]
        p = fisher_exact(tab, alternative="greater")[1] if ct >= 1 else 1.0
        rows.append({"term_type": label, "term": t, "name": (names or {}).get(t, ""),
                     "namespace": (ns or {}).get(t, ""), "n_test_with_term": ct, "n_test": nt,
                     "n_background_with_term": cb, "n_background": nb,
                     "fold": (ct / nt) / (cb / nb) if nt and cb else np.nan, "p": p})
    df = pd.DataFrame(rows)
    if len(df):
        df["fdr_bh"] = bh(df["p"].values)
        df = df.sort_values("p")
        df["reportable"] = (df.n_test_with_term >= min_test) & (df.fdr_bh < 0.05)
    return df


class FuncDB:
    def __init__(self):
        self.sb = sqlite3.connect(f"file:{env('SB_DB')}?mode=ro", uri=True)
        self.zm = sqlite3.connect(f"file:{env('ZM_DB')}?mode=ro", uri=True)
        self._cache = {}

    def rec(self, which, gid):
        key = (which, gid)
        if key not in self._cache:
            con = self.sb if which == "sb" else self.zm
            r = con.execute("select gene_id, preferred_name, function_phrase, function_sentence, annotation_abstract "
                            "from genes where gene_id = ?", (gid,)).fetchone()
            self._cache[key] = r
        return self._cache[key]


def keyword_hits(text):
    hits = {}
    if not text:
        return hits
    sents = re.split(r"(?<=[.;])\s+", text)
    for k, rx in _KW.items():
        ms = [s.strip() for s in sents if rx.search(s)]
        if ms:
            hits[k] = ms
    return hits


def ortholog_ids(gs_row, sp):
    if gs_row is None or gs_row.get(f"{sp}_status") != "1_syntenic_ortholog":
        return []
    return [x for x in re.split(r"[,;]", str(gs_row.get(f"{sp}_orthologs", ""))) if x and x != "nan"]


def function_record(gene, gs_row, fdb, rice_dl):
    """Collect sorghum / maize / rice evidence for one sorghum gene. Lookups are by gene ID only;
    aliases are never used (the Sorghum DB's 'Y1' alias points to the wrong gene)."""
    out = {"gene": gene}
    r = fdb.rec("sb", gene)
    out["sorghum_name"] = r[1] if r else ""
    out["sorghum_function"] = r[3] if r else ""
    sb_text = " ".join(x for x in (r[2:5] if r else []) if x)
    if gene == Y1_GENE:
        out["sorghum_name"] = "Y1 (yellow seed1; corrected: the DB alias 'Y1' points to Sobic.001G397900)"
    zm_ids = ortholog_ids(gs_row, "Zmays")
    zm_recs = [fdb.rec("zm", z) for z in zm_ids]
    out["maize_syntenic_orthologs"] = ",".join(zm_ids)
    out["maize_names"] = ";".join((x[1] or "") if x else "(no DB record)" for x in zm_recs)
    out["maize_function_sentence"] = " | ".join((x[3] or "") for x in zm_recs if x)
    zm_text = " ".join(" ".join(y for y in x[2:5] if y) for x in zm_recs if x)
    os_ids = ortholog_ids(gs_row, "Osativa")
    out["rice_syntenic_orthologs"] = ",".join(os_ids)
    bh_ = rice_dl.get(gene)
    if bh_ and bh_[0] in os_ids:
        out["rice_defline(Phytozome_best_hit=syntenic)"] = bh_[1]
        os_text = bh_[1]
    else:
        out["rice_defline(Phytozome_best_hit=syntenic)"] = "" if not bh_ else f"(best rice hit {bh_[0]} is not the syntenic ortholog)"
        os_text = ""
    hz, hs, ho = keyword_hits(zm_text), keyword_hits(sb_text), keyword_hits(os_text)
    zm_short = " ".join(" ".join(y for y in x[2:4] if y) for x in zm_recs if x)  # phrase + sentence
    h1 = set(keyword_hits(zm_short)) | set(ho)
    cats = sorted(set(hz) | set(ho))
    out["domestication_categories(maize/rice)"] = ",".join(cats)
    out["keyword_tier"] = ("1:maize_phrase_or_sentence_or_rice_defline" if h1 else
                           "2:maize_abstract_only" if cats else "")
    out["domestication_categories(sorghum_DB)"] = ",".join(sorted(hs))
    out["maize_quotes"] = " || ".join(f"[{k}] {s}" for k in sorted(hz) for s in hz[k][:2])
    out["rice_quotes"] = " || ".join(f"[{k}] {s}" for k in sorted(ho) for s in ho[k][:1])
    out["sorghum_quotes"] = " || ".join(f"[{k}] {s}" for k in sorted(hs) for s in hs[k][:2])
    return out
