#!/usr/bin/env python3
"""Canonical Swan varset / hetsig / lofplat / lofset processing helper.

Operates on a single canonical chromosome-wide normalized BCF stream
(`bcftools norm -m -any -f $REF --old-rec-tag ORIG_VAR | bcftools view -e 'ALT="*"' | bcftools sort | bcftools norm -d exact`)
paired in lockstep with the SnpEff 5.1 annotation VCF produced from the same
normalized BCF.

Key invariants enforced:
- Exact 1-to-1 `(CHROM, POS, REF, ALT)` key parity between normalized genotypes
  and SnpEff annotations (raises ValueError on any mismatch).
- Zero `&`-joined multi-gene fusion names in `varset` or `lofset`.
- Full-diploid genotype calling only (`0/0`, `0/1`, `1/0`, `1/1` after `|`->`/`);
  partial calls (`0/.`, `./1`, etc.) and missing calls (`.`, `./.`) are treated
  identically as missing in hetsig, lofplat, lofset, and varset.
- Unrounded `M2 >= 0.70` (default), `AF <= 0.10`, `MAC >= 3`, `call_rate >= 0.80`.
- Strict chromosome sample-order verification across chromosomes.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

IMPACT_RANK = {"H": 3, "M": 2, "S": 1}


def check_sample_order(vcf_paths: Sequence[str], bcftools: str = "bcftools") -> List[str]:
    """Verify all chromosome VCF/BCF files have identical sample order; return sample list."""
    if not vcf_paths:
        raise ValueError("No VCF/BCF paths provided to check_sample_order")
    ref_samples: Optional[List[str]] = None
    ref_path = ""
    for path in vcf_paths:
        out = subprocess.check_output([bcftools, "query", "-l", path], text=True)
        samples = [line.strip() for line in out.splitlines() if line.strip()]
        if not samples:
            raise ValueError(f"Empty sample header in {path}")
        if ref_samples is None:
            ref_samples = samples
            ref_path = path
        elif samples != ref_samples:
            raise ValueError(
                f"Sample order mismatch between {ref_path} (n={len(ref_samples)}) "
                f"and {path} (n={len(samples)})"
            )
    assert ref_samples is not None
    return ref_samples


def parse_ann_for_alt(ann_field: str, alt: str) -> Tuple[Dict[str, str], int]:
    """Return `(mapping {gene_id: highest_class}, n_rejected_amp)` for single-gene ANN entries matching `alt`.

    Classes:
      - 'H': SnpEff impact == 'HIGH'
      - 'M': SnpEff impact == 'MODERATE'
      - 'S': SnpEff impact == 'LOW' and 'synonymous_variant' in consequence

    Any `&`-joined gene/fusion identifier (e.g., `Sobic.001G015700&Sobic.001G015800`)
    is explicitly rejected so fake fused gene names never enter downstream tables.
    """
    if not ann_field or ann_field == ".":
        return {}, 0
    best: Dict[str, str] = {}
    rejected_amp = 0
    for entry in ann_field.split(","):
        parts = entry.split("|")
        if len(parts) < 5:
            continue
        allele, effect, impact, gene_name, gene_id = (
            parts[0],
            parts[1],
            parts[2],
            parts[3],
            parts[4],
        )
        if allele != alt:
            continue
        gene = gene_name.strip() or gene_id.strip()
        if not gene:
            continue
        if "&" in gene or "&" in gene_id:
            if impact in ("HIGH", "MODERATE"):
                rejected_amp += 1
            continue
        if impact == "HIGH":
            cls = "H"
        elif impact == "MODERATE":
            cls = "M"
        elif impact == "LOW" and "synonymous_variant" in effect:
            cls = "S"
        else:
            continue
        prev = best.get(gene)
        if prev is None or IMPACT_RANK[cls] > IMPACT_RANK[prev]:
            best[gene] = cls
    return best, rejected_amp


def _parse_gt_ad(cell: str) -> Tuple[int, int]:
    """Parse a single `GT:AD` cell.

    Returns `(dosage, alt_reads)` where dosage is:
      0 = hom-ref (`0/0`)
      1 = het (`0/1` or `1/0`)
      2 = hom-alt (`1/1`)
     -1 = missing or partial (`./.`, `.`, `0/.`, `./1`, etc.)
    """
    colon = cell.find(":")
    if colon == -1:
        gt_raw = cell
        ad_raw = ""
    else:
        gt_raw = cell[:colon]
        ad_raw = cell[colon + 1 :]

    gt = gt_raw.replace("|", "/")
    if gt == "0/0":
        dos = 0
    elif gt == "0/1" or gt == "1/0":
        dos = 1
    elif gt == "1/1":
        dos = 2
    else:
        dos = -1

    alt_reads = 0
    if ad_raw and ad_raw != ".":
        comma = ad_raw.find(",")
        if comma != -1:
            second = ad_raw[comma + 1 :]
            comma2 = second.find(",")
            if comma2 != -1:
                second = second[:comma2]
            if second and second != ".":
                try:
                    alt_reads = int(second)
                except ValueError:
                    alt_reads = 0
    return dos, alt_reads


def process_chunk(
    norm_bcf: str,
    ann_vcf: str,
    region: str,
    out_dir: str,
    n_samples: int,
    m2_min: float = 0.70,
    af_max: float = 0.10,
    mac_min: int = 3,
    callrate_min: float = 0.80,
    bcftools: str = "bcftools",
) -> Dict[str, int]:
    """Process one non-overlapping genomic chunk in lockstep from normalized BCF + SnpEff VCF."""
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    cmd_gt = [
        bcftools,
        "query",
        "-r",
        region,
        "--regions-overlap",
        "0",
        "-f",
        "%CHROM\t%POS\t%REF\t%ALT\t%INFO/ORIG_VAR[\t%GT:%AD]\n",
        norm_bcf,
    ]
    cmd_ann = [
        bcftools,
        "query",
        "-r",
        region,
        "--regions-overlap",
        "0",
        "-f",
        "%CHROM\t%POS\t%REF\t%ALT\t%INFO/ANN\n",
        ann_vcf,
    ]

    gt_err_path = out_path / "gt.stderr.log"
    ann_err_path = out_path / "ann.stderr.log"
    gt_err_fh = open(gt_err_path, "w")
    ann_err_fh = open(ann_err_path, "w")
    p_gt = subprocess.Popen(cmd_gt, stdout=subprocess.PIPE, stderr=gt_err_fh, text=True)
    p_ann = subprocess.Popen(cmd_ann, stdout=subprocess.PIPE, stderr=ann_err_fh, text=True)
    assert p_gt.stdout is not None and p_ann.stdout is not None

    # lofplat accumulators: (vtype, m2bin, sample_idx) -> [n_het, n_homalt, n_called]
    lofplat_counts: Dict[Tuple[str, int, int], List[int]] = {}
    lofplat_sites_by_bin: Dict[Tuple[str, int], int] = defaultdict(int)
    # hetsig hist accumulators
    hetsig_hist: Dict[Tuple[str, str, str, str], int] = defaultdict(int)
    hetsig_n: Dict[Tuple[str, str], int] = defaultdict(int)

    stats = {
        "total_alleles": 0,
        "high_alleles": 0,
        "lofset_rows": 0,
        "varset_variants": 0,
        "varset_rows": 0,
        "rejected_amp_ann": 0,
    }

    hetsig_file = gzip.open(out_path / "hetsig.tsv.gz", "wt", compresslevel=1)
    varset_sites_file = open(out_path / "varset_sites.tsv", "w")
    varset_dosage_file = gzip.open(out_path / "varset_dosage.tsv.gz", "wt", compresslevel=1)
    lofset_sites_file = open(out_path / "lofset_sites.tsv", "w")
    lofset_ids_file = open(out_path / "lofset_ids.txt", "w")

    try:
        while True:
            gt_line = p_gt.stdout.readline()
            ann_line = p_ann.stdout.readline()
            if not gt_line and not ann_line:
                break
            if bool(gt_line) != bool(ann_line):
                raise ValueError(
                    f"Record count mismatch in region {region}: "
                    f"gt_eof={not gt_line}, ann_eof={not ann_line}"
                )

            gt_fields = gt_line.rstrip("\n").split("\t")
            ann_fields = ann_line.rstrip("\n").split("\t")
            if len(gt_fields) != 5 + n_samples:
                raise ValueError(
                    f"Expected {5 + n_samples} fields in GT stream, got {len(gt_fields)} "
                    f"at {gt_fields[:4]}"
                )
            if gt_fields[:4] != ann_fields[:4]:
                raise ValueError(
                    f"Canonical key mismatch in region {region}: "
                    f"GT={gt_fields[:4]} vs ANN={ann_fields[:4]}"
                )

            chrom, pos, ref, alt, orig_var = gt_fields[:5]
            if "," in alt or alt == "*":
                raise ValueError(f"Non-canonical ALT encountered: {chrom}:{pos}:{ref}:{alt}")
            ann_str = ann_fields[4] if len(ann_fields) > 4 else ""

            stats["total_alleles"] += 1
            vtype = "SNV" if (len(ref) == 1 and len(alt) == 1) else "indel"

            hr = ht = ha = mi = 0
            rr = rt = ra = 0
            dosages: List[int] = [0] * n_samples
            for idx in range(n_samples):
                dos, ar = _parse_gt_ad(gt_fields[5 + idx])
                dosages[idx] = dos
                if dos == 0:
                    hr += 1
                    rr += ar
                elif dos == 1:
                    ht += 1
                    rt += ar
                elif dos == 2:
                    ha += 1
                    ra += ar
                else:
                    mi += 1
                    rr += ar

            hetsig_file.write(
                f"{chrom}\t{pos}\t{ref}\t{alt}\t{vtype}\t{hr}\t{ht}\t{ha}\t{mi}\t{rr}\t{rt}\t{ra}\n"
            )

            # Update hetsig histogram bins (exact match to original hetsig.slurm binning)
            if ha == 0:
                cl = "0"
            elif ha == 1:
                cl = "1"
            elif ha == 2:
                cl = "2"
            elif ha <= 5:
                cl = "3-5"
            elif ha <= 20:
                cl = "6-20"
            elif ha <= 92:
                cl = "21-92"
            else:
                cl = ">92"
            hetsig_n[(vtype, cl)] += 1
            if ht + ha > 0:
                b1 = min(int(50 * ht / (ht + ha)), 49)
                hetsig_hist[("M1", vtype, cl, str(b1))] += 1
            tot_ad = rr + rt + ra
            if tot_ad > 0:
                m2 = ra / tot_ad
                b2 = min(int(50 * m2), 49)
                hetsig_hist[("M2", vtype, cl, str(b2))] += 1
            else:
                m2 = -1.0
                hetsig_hist[("M2", vtype, cl, "no_alt_reads")] += 1

            gene_classes, n_rej_amp = parse_ann_for_alt(ann_str, alt)
            stats["rejected_amp_ann"] += n_rej_amp
            if not gene_classes:
                continue

            high_genes = sorted(g for g, c in gene_classes.items() if c == "H")
            if high_genes:
                stats["high_alleles"] += 1
                m2bin = int(20 * m2) if tot_ad > 0 else -1
                if m2bin == 20:
                    m2bin = 20
                lofplat_sites_by_bin[(vtype, m2bin)] += 1
                for idx, dos in enumerate(dosages):
                    if dos >= 0:
                        key = (vtype, m2bin, idx)
                        acc = lofplat_counts.get(key)
                        if acc is None:
                            acc = [0, 0, 0]
                            lofplat_counts[key] = acc
                        if dos == 1:
                            acc[0] += 1
                        elif dos == 2:
                            acc[1] += 1
                        acc[2] += 1

                if tot_ad > 0 and m2 >= m2_min:
                    vid = f"{chrom}:{pos}:{ref}:{alt}"
                    lofset_ids_file.write(vid + "\n")
                    for g in high_genes:
                        lofset_sites_file.write(
                            f"{chrom}\t{pos}\t{ref}\t{alt}\t{vtype}\t{g}\t{m2:.6f}\t{orig_var}\n"
                        )
                        stats["lofset_rows"] += 1

            # Varset extraction (unrounded M2 >= m2_min, call_rate >= callrate_min, AF <= af_max, MAC >= mac_min)
            n_called = hr + ht + ha
            if n_called == 0:
                continue
            call_rate = n_called / n_samples
            if call_rate < callrate_min:
                continue
            if tot_ad <= 0 or m2 < m2_min:
                continue
            alt_alleles = ht + 2 * ha
            ref_alleles = 2 * hr + ht
            af = alt_alleles / (2 * n_called)
            mac = min(alt_alleles, ref_alleles)
            if af > af_max or mac < mac_min:
                continue

            vid = f"{chrom}:{pos}:{ref}:{alt}"
            stats["varset_variants"] += 1
            for g in sorted(gene_classes):
                cls = gene_classes[g]
                assert "&" not in g, f"Forbidden &-joined gene leaked: {g}"
                varset_sites_file.write(
                    f"{chrom}\t{pos}\t{ref}\t{alt}\t{vtype}\t{cls}\t{g}\t"
                    f"{m2:.6f}\t{af:.6f}\t{mac}\t{call_rate:.6f}\t{orig_var}\n"
                )
                stats["varset_rows"] += 1
            dos_str = "\t".join("NA" if d < 0 else str(d) for d in dosages)
            varset_dosage_file.write(f"{vid}\t{dos_str}\n")

    finally:
        hetsig_file.close()
        varset_sites_file.close()
        varset_dosage_file.close()
        lofset_sites_file.close()
        lofset_ids_file.close()
        gt_err_fh.close()
        ann_err_fh.close()

    rc_gt = p_gt.wait()
    rc_ann = p_ann.wait()
    if rc_gt != 0:
        gt_err = gt_err_path.read_text(errors="replace")
        raise RuntimeError(f"bcftools query GT failed ({rc_gt}) for {region}: {gt_err}")
    if rc_ann != 0:
        ann_err = ann_err_path.read_text(errors="replace")
        raise RuntimeError(f"bcftools query ANN failed ({rc_ann}) for {region}: {ann_err}")
    gt_err_path.unlink(missing_ok=True)
    ann_err_path.unlink(missing_ok=True)

    with open(out_path / "lofplat_counts.tsv", "w") as f:
        for (vtype, m2bin, idx), (nh, na, nc) in sorted(lofplat_counts.items()):
            f.write(f"{vtype}\t{m2bin}\t{idx}\t{nh}\t{na}\t{nc}\n")

    with open(out_path / "lofplat_sites_by_bin.tsv", "w") as f:
        for (vtype, m2bin), cnt in sorted(lofplat_sites_by_bin.items()):
            f.write(f"{vtype}\t{m2bin}\t{cnt}\n")

    with open(out_path / "hetsig_hist.tsv", "w") as f:
        for (metric, vtype, cl, b), cnt in sorted(hetsig_hist.items()):
            f.write(f"{metric}\t{vtype}\t{cl}\t{b}\t{cnt}\n")
        for (vtype, cl), cnt in sorted(hetsig_n.items()):
            f.write(f"N\t{vtype}\t{cl}\tall\t{cnt}\n")

    with open(out_path / "stats.json", "w") as f:
        json.dump(stats, f, indent=2)

    return stats


def merge_chunks(
    chunks_tsv: str,
    chunk_root: str,
    samples_txt: str,
    out_root: str,
) -> None:
    """Merge per-chunk outputs into final canonical hetsig/lofplat/lofset/varset directories."""
    samples = [s.strip() for s in Path(samples_txt).read_text().splitlines() if s.strip()]
    root = Path(out_root)
    hetsig_dir = root / "hetsig_canonical"
    lofplat_dir = root / "lofplat_canonical"
    lofset_dir = root / "lofset_canonical"
    varset_dir = root / "varset_canonical"
    for d in (hetsig_dir / "sites", lofplat_dir, lofset_dir, varset_dir):
        d.mkdir(parents=True, exist_ok=True)

    # Read ordered chunk list
    by_chr: Dict[str, List[Path]] = defaultdict(list)
    all_chunks: List[Path] = []
    with open(chunks_tsv) as f:
        for line in f:
            parts = line.strip().split("\t")
            if not parts or not parts[0]:
                continue
            chrom, start = parts[0], int(parts[1])
            cdir = Path(chunk_root) / f"c{chrom}_{start:09d}"
            if not cdir.is_dir():
                raise FileNotFoundError(f"Missing chunk output directory: {cdir}")
            by_chr[chrom].append(cdir)
            all_chunks.append(cdir)

    # 1. hetsig per-chromosome sites + global hist
    hetsig_header = (
        "chrom\tpos\tref\talt\ttype\tn_homref\tn_het\tn_homalt\tn_miss\t"
        "alt_reads_homref_or_miss\talt_reads_het\talt_reads_homalt\n"
    )
    for chrom, cdirs in sorted(by_chr.items(), key=lambda kv: (int(kv[0]) if kv[0].isdigit() else 999, kv[0])):
        with open(hetsig_dir / "sites" / f"chr{chrom}.tsv.gz", "wb") as out_b:
            out_b.write(gzip.compress(hetsig_header.encode("utf-8"), compresslevel=1))
            for cdir in cdirs:
                with open(cdir / "hetsig.tsv.gz", "rb") as src_b:
                    while True:
                        buf = src_b.read(1 << 20)
                        if not buf:
                            break
                        out_b.write(buf)

    hist_acc: Dict[Tuple[str, str, str, str], int] = defaultdict(int)
    for cdir in all_chunks:
        with open(cdir / "hetsig_hist.tsv") as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                hist_acc[(p[0], p[1], p[2], p[3])] += int(p[4])
    with open(hetsig_dir / "hist.tsv", "w") as f:
        for k, v in sorted(hist_acc.items()):
            f.write("\t".join(k) + f"\t{v}\n")

    # 2. lofplat counts & sites_by_bin
    lp_counts: Dict[Tuple[str, str, int], List[int]] = {}
    lp_bins: Dict[Tuple[str, int], int] = defaultdict(int)
    for cdir in all_chunks:
        with open(cdir / "lofplat_counts.tsv") as f:
            for line in f:
                vtype, m2bin_s, idx_s, nh, na, nc = line.rstrip("\n").split("\t")
                key = (samples[int(idx_s)], vtype, int(m2bin_s))
                acc = lp_counts.get(key)
                if acc is None:
                    acc = [0, 0, 0]
                    lp_counts[key] = acc
                acc[0] += int(nh)
                acc[1] += int(na)
                acc[2] += int(nc)
        with open(cdir / "lofplat_sites_by_bin.tsv") as f:
            for line in f:
                vtype, m2bin_s, cnt = line.rstrip("\n").split("\t")
                lp_bins[(vtype, int(m2bin_s))] += int(cnt)
    with open(lofplat_dir / "counts.tsv", "w") as f:
        f.write("sample\ttype\tm2bin\tn_het\tn_homalt\tn_called\n")
        for (sname, vtype, m2bin), (nh, na, nc) in sorted(lp_counts.items()):
            f.write(f"{sname}\t{vtype}\t{m2bin}\t{nh}\t{na}\t{nc}\n")
    with open(lofplat_dir / "sites_by_bin.tsv", "w") as f:
        f.write("type\tm2bin\tn_sites\n")
        for (vtype, m2bin), cnt in sorted(lp_bins.items()):
            f.write(f"{vtype}\t{m2bin}\t{cnt}\n")

    # 3. lofset sites & per-chr ID lists (for optional BCF subsetting)
    with open(lofset_dir / "sites.tsv", "w") as out_lof:
        out_lof.write("chrom\tpos\tref\talt\ttype\tgene\tM2\torig_var\n")
        for cdir in all_chunks:
            with open(cdir / "lofset_sites.tsv") as src:
                for line in src:
                    out_lof.write(line)
    for chrom, cdirs in by_chr.items():
        with open(lofset_dir / f"chr{chrom}_ids.txt", "w") as out_id:
            for cdir in cdirs:
                with open(cdir / "lofset_ids.txt") as src:
                    for line in src:
                        out_id.write(line)

    # 4. varset samples, sites, dosage, and QC summary
    (varset_dir / "samples.txt").write_text("\n".join(samples) + "\n")
    n_sites_rows = 0
    n_dosage_rows = 0
    class_counts: Dict[str, int] = defaultdict(int)
    type_counts: Dict[str, int] = defaultdict(int)
    with open(varset_dir / "sites.tsv", "w") as out_sites:
        out_sites.write("chrom\tpos\tref\talt\ttype\tclass\tgene\tM2\taf\tmac\tcall_rate\torig_var\n")
        for cdir in all_chunks:
            with open(cdir / "varset_sites.tsv") as src:
                for line in src:
                    parts = line.rstrip("\n").split("\t")
                    if "&" in parts[6]:
                        raise AssertionError(f"Forbidden &-joined gene in varset: {parts[6]}")
                    class_counts[parts[5]] += 1
                    type_counts[parts[4]] += 1
                    n_sites_rows += 1
                    out_sites.write(line)

    with open(varset_dir / "dosage.tsv.gz", "wb") as out_dos:
        for cdir in all_chunks:
            with open(cdir / "varset_dosage.tsv.gz", "rb") as src_b:
                while True:
                    buf = src_b.read(1 << 20)
                    if not buf:
                        break
                    out_dos.write(buf)
            with open(cdir / "stats.json") as sf:
                st = json.load(sf)
                n_dosage_rows += int(st["varset_variants"])

    summary = {
        "n_samples": len(samples),
        "varset_allele_gene_rows": n_sites_rows,
        "varset_unique_variants": n_dosage_rows,
        "class_counts": dict(class_counts),
        "type_counts": dict(type_counts),
    }
    (varset_dir / "qc_summary.json").write_text(json.dumps(summary, indent=2) + "\n")


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Canonical Swan varset/hetsig/lofplat/lofset helper")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_chk = sub.add_parser("check-samples", help="Verify identical sample order across chromosomes")
    p_chk.add_argument("--out", required=True, help="Output samples.txt path")
    p_chk.add_argument("--bcftools", default="bcftools")
    p_chk.add_argument("vcfs", nargs="+")

    p_chunk = sub.add_parser("chunk", help="Process one non-overlapping chunk")
    p_chunk.add_argument("--norm-bcf", required=True)
    p_chunk.add_argument("--ann-vcf", required=True)
    p_chunk.add_argument("--region", required=True)
    p_chunk.add_argument("--out-dir", required=True)
    p_chunk.add_argument("--n-samples", type=int, required=True)
    p_chunk.add_argument("--m2-min", type=float, default=0.70)
    p_chunk.add_argument("--af-max", type=float, default=0.10)
    p_chunk.add_argument("--mac-min", type=int, default=3)
    p_chunk.add_argument("--callrate-min", type=float, default=0.80)
    p_chunk.add_argument("--bcftools", default="bcftools")

    p_merge = sub.add_parser("merge", help="Merge chunk outputs")
    p_merge.add_argument("--chunks-tsv", required=True)
    p_merge.add_argument("--chunk-root", required=True)
    p_merge.add_argument("--samples", required=True)
    p_merge.add_argument("--out-root", required=True)

    args = ap.parse_args(argv)
    if args.cmd == "check-samples":
        samples = check_sample_order(args.vcfs, bcftools=args.bcftools)
        Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        Path(args.out).write_text("\n".join(samples) + "\n")
        print(f"Verified identical sample order across {len(args.vcfs)} VCFs (n={len(samples)})")
        return 0
    if args.cmd == "chunk":
        st = process_chunk(
            norm_bcf=args.norm_bcf,
            ann_vcf=args.ann_vcf,
            region=args.region,
            out_dir=args.out_dir,
            n_samples=args.n_samples,
            m2_min=args.m2_min,
            af_max=args.af_max,
            mac_min=args.mac_min,
            callrate_min=args.callrate_min,
            bcftools=args.bcftools,
        )
        print(f"chunk {args.region}: {json.dumps(st)}")
        return 0
    if args.cmd == "merge":
        merge_chunks(
            chunks_tsv=args.chunks_tsv,
            chunk_root=args.chunk_root,
            samples_txt=args.samples,
            out_root=args.out_root,
        )
        print(f"Merged canonical outputs into {args.out_root}")
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
