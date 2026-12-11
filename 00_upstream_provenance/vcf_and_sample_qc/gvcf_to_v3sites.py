"""One sample, one contig: genotypes at the v3 positions from variant-only GenotypeGVCFs output
plus the gVCF's own reference blocks (python 3.9, standard library). Called by
genotype_gvcfs.slurm; writes VCF text (GT:AD:DP) to stdout.

Genotyping only variant sites is far faster than --include-non-variant-sites, which evaluates
every base of the contig. The reference calls GATK then does not emit are read from the gVCF:

At each v3 position, in this order:
1. GenotypeGVCFs emitted a variant record here: that record (or records) is used as is.
2. A gVCF variant record that starts upstream and spans this position, where an allele in the
   sample's genotype alters this reference base (a deletion over it, or <NON_REF>): ./. (the
   sample lacks this base on at least one haplotype; a joint call gives '*' or missing).
3. A gVCF record covering this position, i.e. a reference block or a site GATK did not emit
   after re-genotyping:
     GT 0/0 with depth > 0 and GQ > 0 -> 0/0, DP = the block's MIN_DP (or the site's DP);
     otherwise                        -> ./.
   (GenotypeGVCFs with --include-non-variant-sites likewise makes a reference call with GQ 0 or
   depth 0 a no-call.) A site GATK dropped is taken from HaplotypeCaller's own 0/0 call, not
   re-genotyped; for one sample the two agree almost always, and GQ > 0 is required.
4. No gVCF record covers the position: no record (v4_edit.py counts it as no_record).
Non-variant output records carry REF = the first base of the v3 REF (from --sites), so
v4_edit.py can reconcile them with any v3 record at the position.

Inputs (tab-separated, sorted by POS, one contig):
  --sites      POS, REF first base               (v3 positions, unique)
  --variants   POS, REF, ALT, GT, AD, DP         (bcftools query of the GenotypeGVCFs output)
  --gvcf       POS, END, REF, ALT, GT, DP, MIN_DP, GQ (bcftools query of the gVCF; END '.' for sites)
"""
import argparse
import sys
from collections import deque


def records(path):
    with open(path) as f:
        for line in f:
            yield line.rstrip("\n").split("\t")


def alters(rec, pos):
    """Whether an allele in the genotype of a variant record starting before pos changes the
    reference base at pos (deletes or replaces it). <NON_REF> or an unparseable call counts as
    altering, conservatively."""
    p, _, ref, alt, gt = rec[:5]
    alleles = [ref] + alt.split(",")
    o = pos - p
    for x in gt.replace("|", "/").split("/"):
        if x in ("0", "."):
            continue
        if not x.isdigit() or int(x) >= len(alleles):
            return True
        a = alleles[int(x)]
        if a in ("<NON_REF>", "*"):
            return True
        k = 0  # common prefix
        while k < min(len(a), len(ref)) and a[k] == ref[k]:
            k += 1
        s_ = 0  # common suffix, not overlapping the prefix
        while s_ < min(len(a), len(ref)) - k and a[-1 - s_] == ref[-1 - s_]:
            s_ += 1
        if k <= o < len(ref) - s_:
            return True
    return False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--contig", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--contigs", required=True, help="contig_order.txt, for the header")
    ap.add_argument("--sites", required=True)
    ap.add_argument("--variants", required=True)
    ap.add_argument("--gvcf", required=True)
    a = ap.parse_args()

    out = sys.stdout
    out.write("##fileformat=VCFv4.2\n")
    for c in (x.strip() for x in open(a.contigs) if x.strip()):
        out.write(f"##contig=<ID={c}>\n")
    out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
              '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
              '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
              f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{a.sample}\n")

    variants = {}
    for pos, ref, alt, gt, ad, dp in records(a.variants):
        variants.setdefault(int(pos), []).append((ref, alt, gt, ad, dp))

    gv = records(a.gvcf)
    active = deque()  # gVCF records whose span may still cover the current position
    nxt = next(gv, None)
    last = 0
    for pos, ref0 in records(a.sites):
        pos = int(pos)
        if pos <= last:
            sys.exit(f"{a.contig}: sites not sorted/unique at {pos}")
        last = pos
        while nxt is not None and int(nxt[0]) <= pos:
            p, end, ref, alt, gt, dp, mindp, gq = nxt
            p = int(p)
            e = int(end) if end not in (".", "") else p + len(ref) - 1
            active.append((p, e, ref, alt, gt, dp, mindp, gq))
            nxt = next(gv, None)
        if active and any(r[1] < pos for r in active):
            active = deque(r for r in active if r[1] >= pos)
        covering = [r for r in active if r[0] <= pos]

        if pos in variants:
            for ref, alt, gt, ad, dp in variants[pos]:
                out.write(f"{a.contig}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t.\tGT:AD:DP\t{gt}:{ad}:{dp}\n")
            continue
        if not covering:
            continue
        upstream_del = [r for r in covering if r[0] < pos and r[3] not in ("<NON_REF>", ".") and alters(r, pos)]
        # everything else covering the position speaks for the reference base here: a reference
        # block, a site starting here, or an upstream deletion candidate genotyped 0/0
        here = [r for r in covering if r not in upstream_del]
        gt, dp = "./.", "."
        if not upstream_del and here:
            r = here[-1]  # the record starting latest, i.e. at or nearest before this position
            g = r[4].replace("|", "/")
            depth = r[6] if r[6] not in (".", "") else r[5]
            if (g == "0/0" and depth not in (".", "") and int(depth) > 0
                    and r[7] not in (".", "") and int(r[7]) > 0):
                gt, dp = "0/0", depth
        out.write(f"{a.contig}\t{pos}\t.\t{ref0}\t.\t.\t.\t.\tGT:AD:DP\t{gt}:.:{dp}\n")


if __name__ == "__main__":
    main()
