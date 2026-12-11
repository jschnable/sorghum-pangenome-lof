"""Check v4 against v3 and against the intended edits, genome-wide (python 3.9, stdlib).

1. Sites and unchanged samples: for the samples v4 should leave alone, `bcftools query` of
   CHROM:POS:REF:ALT plus their GTs must give identical lines from v3 and v4, record for
   record, and both files must end together. Both queries list the same samples and v4 keeps
   v3's sample order, so the column order is the same whichever order bcftools uses.
2. Edited and swapped samples, mapped by the column header bcftools prints (-H):
     every edited sample (recode or blank, swapped or not): no het call left
     recode/blank, not swapped: homozygous and missing calls identical to v3; a v3 het is now
                                missing (blank) or homozygous for one of its two alleles (recode)
     swapped: homozygous agreement with v3 reported, at SNPs and at indels separately; for a
              sample genotyped from a gVCF the SNP agreement must reach --min-insert-agreement
              (v3 holds its 2026 library, the same seed lot)
3. Edit counts from v4_edit.py, which must cover every record: inserted samples may lack a
   matching gVCF genotype (beyond the expected ./. at a second record sharing a position) at no
   more than --max-insert-unmatched of records; recode samples may lack read counts at no more
   than --max-no-read-counts of their het calls; a read-counts-only gVCF must agree with the
   sample's own column at >= --min-counts-gvcf-agreement of homozygous SNP calls (same reads).
   Every counter must be present and the outcomes must add up (recode outcomes = hets; blank
   outcomes = hets; insert statuses = records). Inserted samples may be no-calls at no more
   than --max-insert-nocall of records.
4. Swapped 1031 columns (unedited): the v4 genotype must equal the selected 1031 source column at
   every record (--vcf1031), so the swap took the intended column.
All bcftools queries must exit 0 and end together.
Writes a per-sample table and exits non-zero on any failure.
"""
import argparse
import subprocess
import sys
from collections import Counter, defaultdict


def read_tsv(path):
    with open(path) as f:
        head = f.readline().rstrip("\n").split("\t")
        return [dict(zip(head, line.rstrip("\n").split("\t"))) for line in f if line.strip()]


def stream(path, samples, header):
    cmd = ["bcftools", "query"] + (["-H"] if header else []) + ["-s", ",".join(samples), "-f",
                                                                "%CHROM:%POS:%REF:%ALT[\t%GT]\n", path]
    return subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 22)


def columns(header_line):
    """Sample name per GT column from `bcftools query -H` ('# [1]CHROM:... [2]NAME:GT ...')."""
    out = []
    for field in header_line.lstrip("#").strip().split("\t")[1:]:
        name = field.split("]", 1)[1]
        out.append(name[: -len(":GT")] if name.endswith(":GT") else name)
    return out


def alleles(gt):
    g = gt.replace("|", "/").split("/")
    return None if "." in g else g


def kind(gt):
    g = alleles(gt)
    if g is None:
        return "miss"
    return "het" if len(set(g)) > 1 else "hom"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--v3", required=True)
    ap.add_argument("--v4", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--edit-stats", required=True)
    ap.add_argument("--gvcf-samples", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-insert-agreement", type=float, default=0.97)
    ap.add_argument("--max-insert-unmatched", type=float, default=0.02)
    ap.add_argument("--max-no-read-counts", type=float, default=0.05)
    ap.add_argument("--min-counts-gvcf-agreement", type=float, default=0.99)
    # v3 call rates of these libraries are 0.84-0.85, so ~15% no-calls is normal; the gate is
    # for a gVCF that is mostly empty
    ap.add_argument("--max-insert-nocall", type=float, default=0.30)
    ap.add_argument("--vcf1031", required=True)
    a = ap.parse_args()

    rows = read_tsv(a.samples)
    edit = {r["v4_name"]: r["edit"] for r in rows}
    swapped = {r["v4_name"] for r in rows if r["reason"].startswith("swap")}
    gvcf_rows = read_tsv(a.gvcf_samples)
    inserted = {g["v4_name"] for g in gvcf_rows if g["role"] == "genotypes"}
    counts_only = {g["v4_name"] for g in gvcf_rows if g["role"] == "read_counts"}
    order = [r["v4_name"] for r in rows]
    unchanged = [n for n in order if edit[n] == "none" and n not in swapped]
    special = [n for n in order if n not in unchanged]
    bad = []

    # 1. sites + unchanged samples, genome-wide
    p3, p4 = stream(a.v3, unchanged, False), stream(a.v4, unchanged, False)
    n = 0
    while True:
        l3, l4 = p3.stdout.readline(), p4.stdout.readline()
        if not l3 or not l4:
            if l3 or l4:
                bad.append(f"record count differs: one file ends after {n} records")
            break
        n += 1
        if l3 != l4:
            s3, s4 = l3.rstrip("\n").split("\t"), l4.rstrip("\n").split("\t")
            if s3[0] != s4[0]:
                bad.append(f"record {n}: site differs (v3 {s3[0]}, v4 {s4[0]})")
            else:
                diff = [unchanged[i] for i in range(len(s3) - 1) if s3[i + 1] != s4[i + 1]]
                bad.append(f"record {n} {s3[0]}: unchanged samples differ: {diff[:5]}")
            break
    for p in (p3, p4):
        p.stdout.close()
        if p.wait() != 0:
            bad.append("bcftools query failed in the site/unchanged-sample pass")
    print(f"sites and {len(unchanged)} unchanged samples: {n} records compared"
          + ("" if bad else ", identical"), flush=True)
    if bad:  # the edited-sample comparison assumes the same records in both files
        print("QC FAILED:\n  " + "\n  ".join(bad), file=sys.stderr)
        sys.exit(1)

    # 2. edited and swapped samples
    q3, q4 = stream(a.v3, special, True), stream(a.v4, special, True)
    c3, c4 = columns(q3.stdout.readline()), columns(q4.stdout.readline())
    if set(c3) != set(special) or set(c4) != set(special):
        sys.exit(f"unexpected columns: v3 {c3}, v4 {c4}")
    i3, i4 = {s: i + 1 for i, s in enumerate(c3)}, {s: i + 1 for i, s in enumerate(c4)}
    cnt = defaultdict(Counter)
    m = 0
    while True:
        l3, l4 = q3.stdout.readline(), q4.stdout.readline()
        if not l3 or not l4:
            if l3 or l4:
                sys.exit(f"edited-sample pass: one file ends after {m} records")
            break
        m += 1
        f3, f4 = l3.rstrip("\n").split("\t"), l4.rstrip("\n").split("\t")
        if f3[0] != f4[0]:
            sys.exit(f"edited-sample query out of step: {f3[0]} vs {f4[0]}")
        snp = all(len(x) == 1 and x != "*" for x in f3[0].split(":", 2)[2].replace(":", ",").split(","))
        for s in special:
            g3, g4 = f3[i3[s]], f4[i4[s]]
            k3, k4 = kind(g3), kind(g4)
            x = cnt[s]
            x[f"{k3}->{k4}"] += 1
            if k3 == "hom" and k4 == "hom":
                same = sorted(alleles(g3)) == sorted(alleles(g4))
                x["hom_same" if same else "hom_diff"] += 1
                x[("snp_" if snp else "indel_") + ("hom_same" if same else "hom_diff")] += 1
            if s not in swapped:
                if k3 == "het" and k4 == "hom" and alleles(g4)[0] not in alleles(g3):
                    x["recode_to_other_allele"] += 1
                if k3 != "het" and g3.replace("|", "/") != g4.replace("|", "/"):
                    x["non_het_changed"] += 1
    for p in (q3, q4):
        p.stdout.close()
        if p.wait() != 0:
            sys.exit("bcftools query failed in the edited-sample pass")
    if m != n:
        sys.exit(f"edited-sample pass compared {m} records, site pass {n}")

    with open(a.out, "w") as out:
        out.write("sample\tgroup\thom_agree_v3\tsnp_hom_agree_v3\tindel_hom_agree_v3\thet_left\tdetail\n")
        for s in special:
            x = cnt[s]

            def frac(k):
                t = x[k + "hom_same"] + x[k + "hom_diff"]
                return x[k + "hom_same"] / t if t else float("nan")
            agree, snp_agree, indel_agree = frac(""), frac("snp_"), frac("indel_")
            het_left = sum(v for k, v in x.items() if k.endswith("->het"))
            group = ("swap+" if s in swapped else "") + edit[s]
            out.write(f"{s}\t{group}\t{agree:.4f}\t{snp_agree:.4f}\t{indel_agree:.4f}\t{het_left}\t"
                      + ";".join(f"{k}={v}" for k, v in sorted(x.items())) + "\n")
            print(f"  {s:10s} {group:12s} hom agreement with v3: SNPs {snp_agree:.4f}, indels {indel_agree:.4f}; het left {het_left}")
            if edit[s] != "none" and het_left:
                bad.append(f"{s}: {het_left} het calls left")
            if s not in swapped and edit[s] != "none":
                if x["non_het_changed"]:
                    bad.append(f"{s}: {x['non_het_changed']} homozygous/missing calls changed")
                if x["recode_to_other_allele"]:
                    bad.append(f"{s}: {x['recode_to_other_allele']} hets recoded to an allele they did not carry")
                if edit[s] == "blank" and x["het->hom"]:
                    bad.append(f"{s}: {x['het->hom']} hets became homozygous under blanking")
            if s in inserted and not snp_agree >= a.min_insert_agreement:
                bad.append(f"{s}: homozygous SNP agreement with its v3 (2026) entry {snp_agree:.4f} "
                           f"< {a.min_insert_agreement}: is the gVCF the intended library?")

    # 3. edit counts
    st = defaultdict(Counter)
    for r in read_tsv(a.edit_stats):
        st[r["sample"]][r["count"]] = int(r["n"])
    # every counter v4_edit.py writes must be present (a missing one would read as 0)
    need_insert = ["records", "insert_ok", "insert_no_call", "insert_no_record", "insert_not_diploid",
                   "insert_allele_not_in_record", "insert_other_record_at_pos"]
    need_counts = ["records", "id_snp_hom_compared", "id_snp_hom_agree"]
    need_recode = ["het", "recode_to_ref", "recode_to_alt", "recode_tie", "recode_no_read_counts",
                   "recode_no_read_counts_other_record", "recode_from_nonvariant_gvcf_site"]
    need_blank = ["het", "blanked"]
    for s_, keys in ([(x, need_insert) for x in inserted] + [(x, need_counts) for x in counts_only]
                     + [(x, need_recode if e == "recode" else need_blank) for x, e in edit.items() if e != "none"]):
        absent = [k for k in keys if k not in st[s_]]
        if absent:
            bad.append(f"{s_}: edit stats lack {absent}")
    for s in sorted(inserted | counts_only):
        if st[s]["records"] != n:
            bad.append(f"{s}: edit stats cover {st[s]['records']} records, the VCF has {n}")
    for s in sorted(inserted):
        x = st[s]
        total = sum(v for k, v in x.items() if k.startswith("insert_"))
        if "insert_ok" not in x or total != x["records"]:
            bad.append(f"{s}: insert statuses sum to {total}, records {x['records']}")
        if x["insert_no_call"] > a.max_insert_nocall * max(x["records"], 1):
            bad.append(f"{s}: {x['insert_no_call']} no-calls of {x['records']} records")
    for s, e in edit.items():
        if e == "none":
            continue
        x = st[s]
        outcomes = (["blanked"] if e == "blank" else
                    ["recode_to_ref", "recode_to_alt", "recode_tie", "recode_no_read_counts",
                     "recode_no_read_counts_other_record"])
        if "het" not in x or any(k not in x for k in outcomes):
            bad.append(f"{s}: edit stats incomplete")
        elif sum(x[k] for k in outcomes) != x["het"]:
            bad.append(f"{s}: edit outcomes sum to {sum(x[k] for k in outcomes)}, hets {x['het']}")
        elif x["het"] != cnt[s]["het->miss"] + cnt[s]["het->hom"] and s not in swapped:
            bad.append(f"{s}: edit stats count {x['het']} hets, the v3 comparison {cnt[s]['het->miss'] + cnt[s]['het->hom']}")
    for s in sorted(inserted):
        x = st[s]
        unmatched = x["insert_no_record"] + x["insert_allele_not_in_record"] + x["insert_not_diploid"]
        f = unmatched / max(x["records"], 1)
        print(f"  {s}: {unmatched} of {x['records']} records without a matching gVCF genotype ({f:.2%}); "
              f"{x['insert_other_record_at_pos']} ./. at a second record sharing a position; {x['insert_no_call']} no-calls")
        if f > a.max_insert_unmatched:
            bad.append(f"{s}: {f:.2%} of records without a matching gVCF genotype")
    for s in sorted(counts_only):
        x = st[s]
        if not x["id_snp_hom_compared"]:
            bad.append(f"{s}: read-counts gVCF has no homozygous SNP calls to compare with its column")
            continue
        f = x["id_snp_hom_agree"] / x["id_snp_hom_compared"]
        print(f"  {s}: read-counts gVCF agrees with its own column at {f:.4f} of {x['id_snp_hom_compared']} homozygous SNP calls")
        if f < a.min_counts_gvcf_agreement:
            bad.append(f"{s}: read-counts gVCF agrees with its own column at only {f:.4f}: not the same library?")
    for s, e in edit.items():
        if e == "recode":
            x = st[s]
            f = x["recode_no_read_counts"] / max(x["het"], 1)
            print(f"  {s}: {x['het']} hets; no read counts {x['recode_no_read_counts']} "
                  f"(+{x['recode_no_read_counts_other_record']} at a second record sharing a position), tie {x['recode_tie']}"
                  + (f", recoded to REF from a non-variant gVCF site {x['recode_from_nonvariant_gvcf_site']}"
                     if x["recode_from_nonvariant_gvcf_site"] else ""))
            if f > a.max_no_read_counts:
                bad.append(f"{s}: no read counts for {f:.1%} of het calls")

    # 4. swapped 1031 columns against their selected source column
    src = {r["v4_name"]: r["source"] for r in rows
           if r["v4_name"] in swapped and r["source_type"] == "vcf1031" and r["edit"] == "none"}
    if src:
        r1, r4 = stream(a.vcf1031, sorted(src.values()), True), stream(a.v4, sorted(src), True)
        c1, c4 = columns(r1.stdout.readline()), columns(r4.stdout.readline())
        j1, j4 = {x: i + 1 for i, x in enumerate(c1)}, {x: i + 1 for i, x in enumerate(c4)}
        diff, k = Counter(), 0
        while True:
            l1, l4 = r1.stdout.readline(), r4.stdout.readline()
            if not l1 or not l4:
                if l1 or l4:
                    bad.append(f"swap pass: one file ends after {k} records")
                break
            k += 1
            f1, f4 = l1.rstrip("\n").split("\t"), l4.rstrip("\n").split("\t")
            if f1[0] != f4[0]:
                bad.append(f"swap pass: records out of step at {f1[0]} vs {f4[0]}")
                break
            for name, col in src.items():
                if f1[j1[col]].replace("|", "/") != f4[j4[name]].replace("|", "/"):
                    diff[name] += 1
        for p in (r1, r4):
            p.stdout.close()
            if p.wait() != 0:
                bad.append("bcftools query failed in the swap pass")
        for name, col in sorted(src.items()):
            print(f"  {name}: equals 1031 column {col} at {k - diff[name]} of {k} records")
            if diff[name]:
                bad.append(f"{name}: differs from its source column {col} at {diff[name]} records")
        if k != n:
            bad.append(f"swap pass compared {k} records, site pass {n}")

    if bad:
        print("QC FAILED:\n  " + "\n  ".join(bad), file=sys.stderr)
        sys.exit(1)
    print("QC passed")


if __name__ == "__main__":
    main()
