"""Edit genotypes for the v4 VCF: a filter from uncompressed VCF on stdin to VCF on stdout.

Python 3.9, standard library only (runs on HCC). Called by build_v4_vcf.slurm between
`bcftools view -S v4_include_1031.txt` and the FORMAT strip / rename / INFO refill.

What it does, per record:
1. Appends the samples genotyped from gVCFs (v4_gvcf_samples.tsv, role "genotypes") as new
   columns under their v4 names (build_v4_vcf.slurm puts them back in v3 order afterwards).
   Their per-sample records (genotype_gvcfs.slurm output) are read in step with the main VCF,
   matched on CHROM/POS and on allele sequence (REF padding reconciled). An allele not among
   the record's alleles, a haploid call, or a position with no record gives ./.
2. For the samples in v4_edits.tsv, changes het calls only (homozygous calls are untouched):
     blank   het -> ./.
     recode  het -> homozygous for whichever of its two alleles has more reads (AD); a tie, or
             no read count for either allele, -> ./.
   Read counts come from the record's own AD (read_counts_from = vcf1031) or from the sample's
   gVCF genotyping (read_counts_from = gvcf). From a gVCF record: the AD of each matched allele;
   at a non-variant record (GATK found no alternative allele, so all reads are reference) the
   depth counts for REF and 0 for every other allele; an allele the record does not mention is
   unknown, not 0.
Records at one position (a SNP and an indel) are processed together: where a sample's gVCF
variant matches one of them, the ./. it gives on the others is counted as other_record_at_pos,
not as unmatched. For a read-counts-only gVCF, its homozygous SNP calls are compared with the
sample's own column (id_snp_hom_*), which checks that the gVCF is the same library.
Every other sample's field is passed through byte for byte. Per-sample counts go to --stats.

Contig order: records of both inputs must follow --contig-order (the contig order of
v3_sites.tsv, i.e. of the 1031 VCF's records); the script stops if the main VCF does not.

Usage: python3 v4_edit.py --samples v4_samples.tsv --edits v4_edits.tsv \
           --gvcf-samples v4_gvcf_samples.tsv --gvcf-dir gvcf_genotypes \
           --contig-order contig_order.txt --stats v4_edit_stats.tsv
"""
import argparse
import subprocess
import sys
from collections import Counter, defaultdict

MISSING = "./."


def read_tsv(path):
    with open(path) as f:
        head = f.readline().rstrip("\n").split("\t")
        return [dict(zip(head, line.rstrip("\n").split("\t"))) for line in f if line.strip()]


def to_main_frame(allele, ref_s, ref):
    """Express an allele written against the sample record's REF in the main record's REF frame
    (same POS; REFs differ only by trailing padding, as GATK and a joint call can represent an
    indel differently). None if the two cannot be reconciled."""
    if allele == "*" or ref_s == ref:
        return allele
    if len(ref) > len(ref_s) and ref.startswith(ref_s):
        return allele + ref[len(ref_s):]
    if len(ref_s) > len(ref) and ref_s.startswith(ref):
        tail = ref_s[len(ref):]
        return allele[: len(allele) - len(tail)] if allele.endswith(tail) else None
    return None


class SampleStream:
    """Per-sample records from genotype_gvcfs.slurm, consumed in step with the main VCF. The
    records at the current position are kept, so several main records at one position (a SNP
    and an indel) all see them."""

    def __init__(self, path, contig_rank):
        self.rank = contig_rank
        self.path = path
        cmd = ["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT\t%AD\t%DP]\n", path]
        self.proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
        self.buf = None
        self.last_key, self.last = None, []
        self._next()

    def _next(self):
        line = self.proc.stdout.readline()
        if not line:
            self.buf = None
            return
        c, p, ref, alt, gt, ad, dp = line.rstrip("\n").split("\t")
        if c not in self.rank:
            sys.exit(f"{self.path}: contig {c} not in the contig order")
        key = (self.rank[c], int(p))
        if self.buf is not None and key < (self.buf[0], self.buf[1]):
            sys.exit(f"{self.path}: records out of order at {c}:{p}")
        alts = [a for a in alt.split(",") if a not in (".", "<NON_REF>")]
        self.buf = (key[0], key[1], ref, alts, gt, ad, dp)

    def at(self, rank, pos):
        """All records at (rank, pos); records before it are skipped."""
        key = (rank, pos)
        if key == self.last_key:
            return self.last
        if self.last_key is not None and key < self.last_key:
            sys.exit(f"main VCF out of order at contig rank {rank} position {pos}")
        while self.buf is not None and (self.buf[0], self.buf[1]) < key:
            self._next()
        out = []
        while self.buf is not None and (self.buf[0], self.buf[1]) == key:
            out.append(self.buf)
            self._next()
        self.last_key, self.last = key, out
        return out

    def close(self):
        self.proc.stdout.close()
        if self.proc.wait() != 0:
            sys.exit(f"bcftools query on {self.path} failed")


def to_int(x):
    return int(x) if x not in (".", "") else None


def read_one(rec, ref, alleles):
    """One gVCF record against one main record: (genotype as indices into the main record's
    alleles or None, read counts per main allele with None where unknown or None, status,
    kind, event), kind "variant" or "nonvariant"; event is True when one of the gVCF record's
    ALT alleles is one of the main record's ALT alleles (the same variant)."""
    _, _, ref_s, alts_s, gt, ad, dp = rec
    sample_alleles = [ref_s] + alts_s
    idx = {}
    for i, a in enumerate(sample_alleles):
        m = to_main_frame(a, ref_s, ref)
        idx[i] = alleles.index(m) if m in alleles else None
    event = any(idx[i] is not None and idx[i] > 0 for i in range(1, len(sample_alleles)))
    g = gt.replace("|", "/").split("/")
    if "." in g:
        gi, status = None, "no_call"
    elif len(g) != 2:
        gi, status = None, "not_diploid"
    else:
        gi = [idx.get(int(x)) for x in g]
        status = "ok" if None not in gi else "allele_not_in_record"
        if None in gi:
            gi = None
    counts = None
    if not alts_s:
        depth = to_int(dp)
        if gi is not None and depth:
            counts = [depth] + [0] * (len(alleles) - 1)
    elif ad not in (".", ""):
        counts = [None] * len(alleles)
        for i, v in enumerate(ad.split(",")):
            if i < len(sample_alleles) and idx.get(i) is not None and to_int(v) is not None:
                counts[idx[i]] = (counts[idx[i]] or 0) + int(v)
    return gi, counts, status, ("variant" if alts_s else "nonvariant"), event


def lookup(records, ref, alleles):
    """One sample at one main record, choosing among the gVCF records at the position:
    1. a variant record for the same variant (one of its ALTs is a main ALT), even if its
       genotype cannot be mapped (that is then the answer: ./.);
    2. a non-variant record (the sample is reference here);
    3. a variant record for another variant whose genotype still maps (e.g. 0/0).
    Returns (gi, counts, status, kind, j, event) with j the index of the chosen gVCF record and
    event True only in case 1, or status "no_record"."""
    if not records:
        return None, None, "no_record", None, None, False
    res = [read_one(rec, ref, alleles) for rec in records]
    for j, r in enumerate(res):
        if r[3] == "variant" and r[4]:
            return r[:4] + (j, True)
    for j, r in enumerate(res):
        if r[3] == "nonvariant" and r[0] is not None:
            return r[:4] + (j, False)
    for j, r in enumerate(res):
        if r[0] is not None:
            return r[:4] + (j, False)
    return res[0][:4] + (0, False)


def het_alleles(gt):
    g = gt.replace("|", "/").split("/")
    if len(g) == 2 and "." not in g and g[0] != g[1]:
        return int(g[0]), int(g[1])
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--samples", required=True)
    ap.add_argument("--edits", required=True)
    ap.add_argument("--gvcf-samples", required=True)
    ap.add_argument("--gvcf-dir", required=True)
    ap.add_argument("--contig-order", required=True)
    ap.add_argument("--stats", required=True)
    a = ap.parse_args()

    samples = read_tsv(a.samples)
    v4_by_col = {s["source"]: s["v4_name"] for s in samples if s["source_type"] == "vcf1031"}
    edits = {e["v4_name"]: e for e in read_tsv(a.edits)}
    gvcf_rows = read_tsv(a.gvcf_samples)
    inserted = [g["v4_name"] for g in gvcf_rows if g["role"] == "genotypes"]
    counts_only = [g["v4_name"] for g in gvcf_rows if g["role"] == "read_counts"]
    contigs = [x.strip() for x in open(a.contig_order) if x.strip()]
    rank = {c: i for i, c in enumerate(contigs)}

    streams, col_of = {}, {}
    stats = defaultdict(Counter)
    ad_index = {}
    last = (-1, -1)

    group = []

    def is_snp(alleles):
        return all(len(x) == 1 and x != "*" for x in alleles)

    def flush(group):
        """Process the main records at one position together, so a sample whose gVCF variant
        belongs to one of them is not counted as unmatched on the others."""
        recs = []
        for f in group:
            ref = f[3]
            alleles = [ref] + f[4].split(",")
            fmt = f[8]
            if fmt not in ad_index:
                keys = fmt.split(":")
                ad_index[fmt] = (len(keys), keys.index("AD") if "AD" in keys else None)
            gv = {name: lookup(s.at(rank[f[0]], int(f[1])), ref, alleles) for name, s in streams.items()}
            recs.append((f, alleles, gv))
        # A failure on one main record is explained when every gVCF variant record at the
        # position was matched, as the same variant, by another main record here: the
        # sample's variant belongs to that record. Anything else counts against the gates.
        explained = {}
        for name, st_ in streams.items():
            variants = {j for j, rec in enumerate(st_.last) if rec[3]}
            claimed = {gv[name][4] for _, _, gv in recs if gv[name][2] == "ok" and gv[name][5]}
            explained[name] = bool(variants) and variants <= claimed
        for f, alleles, gv in recs:
            nkeys, iad = ad_index[f[8]]
            for name in inserted:
                gi, ad, status = gv[name][:3]
                if status != "ok" and status != "no_call" and explained[name]:
                    status = "other_record_at_pos"
                stats[name]["records"] += 1
                stats[name]["insert_" + status] += 1
                gt = MISSING if gi is None else "/".join(map(str, gi))
                vals = [gt] + ["."] * (nkeys - 1)
                if iad is not None and ad is not None:
                    vals[iad] = ",".join("." if x is None else str(x) for x in ad)
                f.append(":".join(vals))
            for name in counts_only:
                # identity of a read-counts gVCF: its homozygous SNP calls against the column
                st = stats[name]
                st["records"] += 1
                gi = gv[name][0]
                g = f[col_of[name]].split(":", 1)[0].replace("|", "/").split("/")
                if (gi is not None and is_snp(alleles) and len(g) == 2 and "." not in g
                        and g[0] == g[1] and gi[0] == gi[1]):
                    st["id_snp_hom_compared"] += 1
                    st["id_snp_hom_agree"] += int(g[0]) == gi[0]
            for name, e in edits.items():
                j = col_of[name]
                vals = f[j].split(":")
                h = het_alleles(vals[0])
                if h is None:
                    continue
                st = stats[name]
                st["het"] += 1
                if e["edit"] == "blank":
                    vals[0] = MISSING
                    st["blanked"] += 1
                else:
                    kind = None
                    if e["read_counts_from"] == "gvcf":
                        ad, kind = gv[name][1], gv[name][3]
                    else:
                        ad = None
                        if iad is not None and iad < len(vals) and vals[iad] not in (".", ""):
                            ad = [to_int(x) for x in vals[iad].split(",")]
                    c0 = ad[h[0]] if ad is not None and h[0] < len(ad) else None
                    c1 = ad[h[1]] if ad is not None and h[1] < len(ad) else None
                    if c0 is None or c1 is None:
                        vals[0] = MISSING
                        expl = e["read_counts_from"] == "gvcf" and explained[name] and gv[name][2] != "ok"
                        st["recode_no_read_counts_other_record" if expl else "recode_no_read_counts"] += 1
                    elif c0 == c1:
                        vals[0] = MISSING
                        st["recode_tie"] += 1
                    else:
                        keep = h[0] if c0 > c1 else h[1]
                        vals[0] = f"{keep}/{keep}"
                        st["recode_to_ref" if keep == 0 else "recode_to_alt"] += 1
                        if kind == "nonvariant":
                            st["recode_from_nonvariant_gvcf_site"] += 1
                f[j] = ":".join(vals)
            sys.stdout.write("\t".join(f) + "\n")

    for line in sys.stdin:
        if line.startswith("##"):
            sys.stdout.write(line)
            continue
        if line.startswith("#CHROM"):
            head = line.rstrip("\n").split("\t")
            cols = head[9:]
            missing = set(v4_by_col) - set(cols)
            if missing:
                sys.exit(f"columns missing from the input VCF: {sorted(missing)}")
            for i, c in enumerate(cols):
                if c not in v4_by_col:
                    sys.exit(f"input VCF has column {c}, which v4_samples.tsv does not select")
                col_of[v4_by_col[c]] = 9 + i
            for j, name in enumerate(inserted):
                if name in col_of:
                    sys.exit(f"inserted sample {name} collides with a selected column")
                col_of[name] = len(head) + j
            for name in inserted + counts_only:
                streams[name] = SampleStream(f"{a.gvcf_dir}/{name}.v3sites.vcf.gz", rank)
            for name in edits:
                if name not in col_of:
                    sys.exit(f"edit sample {name} not in the output")
            sys.stdout.write("##v4_edit=genotypes of " + ",".join(inserted) + " from 2025 gVCFs; het calls "
                             "recoded to the majority allele: " + ",".join(n for n, e in edits.items() if e["edit"] == "recode")
                             + "; het calls set missing: " + ",".join(n for n, e in edits.items() if e["edit"] == "blank") + "\n")
            sys.stdout.write("\t".join(head + inserted) + "\n")
            continue

        f = line.rstrip("\n").split("\t")
        if f[0] not in rank:
            sys.exit(f"contig {f[0]} not in the contig order")
        key = (rank[f[0]], int(f[1]))
        if key < last:
            sys.exit(f"main VCF out of contig order at {f[0]}:{f[1]}")
        if key != last and group:
            flush(group)
            group = []
        last = key
        group.append(f)
    if group:
        flush(group)

    for s in streams.values():
        s.close()
    # every counter is written, zeros included, so qc_v4.py can check that they add up
    for name in inserted:
        for k in ("records", "insert_ok", "insert_no_call", "insert_no_record", "insert_not_diploid",
                  "insert_allele_not_in_record", "insert_other_record_at_pos"):
            stats[name][k] += 0
    for name in counts_only:
        for k in ("records", "id_snp_hom_compared", "id_snp_hom_agree"):
            stats[name][k] += 0
    for name, e in edits.items():
        keys = ["het", "blanked"] if e["edit"] == "blank" else [
            "het", "recode_to_ref", "recode_to_alt", "recode_tie", "recode_no_read_counts",
            "recode_no_read_counts_other_record", "recode_from_nonvariant_gvcf_site"]
        for k in keys:
            stats[name][k] += 0
    with open(a.stats, "w") as out:
        out.write("sample\tcount\tn\n")
        for name in sorted(stats):
            for k, v in sorted(stats[name].items()):
                out.write(f"{name}\t{k}\t{v}\n")


if __name__ == "__main__":
    main()
