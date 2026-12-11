#!/usr/bin/env python3
"""
Map a set of k-mer sequences to 108 sorghum pangenome assemblies.

Uses a single-pass sliding window approach: builds a hash set of all query
k-mers (forward + reverse complement), then scans each genome once checking
each window against the set. O(genome_length) per assembly.

Usage:
    python3 map_rescued_to_assemblies.py <kmers.txt> <output_prefix> [--padding N]

Arguments:
    kmers.txt       One k-mer sequence per line. Lines starting with > or # are skipped.
                    Also accepts FASTA format or tab-separated files (first column used).
    output_prefix   Prefix for output files

Options:
    --padding N     Flanking bp for extracted region (default: 5000)

Output:
    <prefix>_genome_hits.tsv    Per-genome summary: sample, n_kmers, chromosome, region, nearby genes
    <prefix>_best_region.fa     FASTA of the region from the genome with the most hits (+ padding)
    <prefix>_nearby_genes.tsv   Genes within 5 kb of k-mer regions in each genome

Example:
    python3 map_rescued_to_assemblies.py my_kmers.txt peak1_results
"""

import os as _os
_ENV_ROOTS = {
    "SORGHUM_HPC_DIR": _os.environ.get("SORGHUM_HPC_DIR", "data/hpc"),
    "SORGHUM_PANGENOME_DIR": _os.environ.get("SORGHUM_PANGENOME_DIR", "data/Common_Data/SorghumPanGenome"),
    "SORGHUM_RNASEQ_QC_DIR": _os.environ.get("SORGHUM_RNASEQ_QC_DIR", "data/hpc/Sorghum_RNAseq_QC"),
    "SORGHUM_VCF_FILTER_DIR": _os.environ.get("SORGHUM_VCF_FILTER_DIR", "data/hpc/sorghum_vcf_filter"),
    "SORGHUM_ULTIMA_DIR": _os.environ.get("SORGHUM_ULTIMA_DIR", "data/hpc/sorghum_ultima"),
    "SORGHUM_EXPRESSION_DIR": _os.environ.get("SORGHUM_EXPRESSION_DIR", "data/Common_Data/Expression/Sorghum"),
    "SORGHUM_HPC_ROOT": _os.environ.get("SORGHUM_HPC_ROOT", "data/hpc"),
    "SORGHUM_ARCHIVE_ROOT": _os.environ.get("SORGHUM_ARCHIVE_ROOT", "data/archive"),
    "SORGHUM_KGWAS_DIR": _os.environ.get("SORGHUM_KGWAS_DIR", "data/hpc/kgwas_sorghum_merged"),
    "SORGHUM_KMER_COUNT_DIR": _os.environ.get("SORGHUM_KMER_COUNT_DIR", "data/hpc/kmer_counting"),
    "SORGHUM_CONDA_ENV": _os.environ.get("SORGHUM_CONDA_ENV", "conda_env"),
    "SORGHUM_SNP_CALLING_DIR": _os.environ.get("SORGHUM_SNP_CALLING_DIR", "data/hpc/snp_calling"),
    "SORGHUM_KGWAS_PAPER_DIR": _os.environ.get("SORGHUM_KGWAS_PAPER_DIR", "data/hpc/kgwas_paper"),
    "SORGHUM_COLLAB_HPC_ROOT": _os.environ.get("SORGHUM_COLLAB_HPC_ROOT", "data/hpc"),
    "SORGHUM_JOINTCALL_DIR": _os.environ.get("SORGHUM_JOINTCALL_DIR", "data/hpc/jointcall"),
    "CONDA_ROOT": _os.environ.get("CONDA_ROOT", "/opt/conda"),
    "SORGHUM_DATA_DIR": _os.environ.get("SORGHUM_DATA_DIR", "data"),
    "SORGHUM_COMMON_DATA_DIR": _os.environ.get("SORGHUM_COMMON_DATA_DIR", "data/Common_Data"),
    "SORGHUM_KMERQC_DIR": _os.environ.get("SORGHUM_KMERQC_DIR", "data/hpc/kmerqc"),
    "HOME": _os.environ.get("HOME", "."),
}
def _p(s: str) -> str:
    return s.format(**_ENV_ROOTS)


import argparse
import gzip
import glob
import os
import sys
from collections import defaultdict

# ======================================================================
# Hardcoded paths to sorghum pangenome resources
# ======================================================================
ASSEMBLY_DIR = _p("/lustre{SORGHUM_PANGENOME_DIR}/output/mc_assemblies")
GFF3_DIR = _p("/lustre{SORGHUM_PANGENOME_DIR}/AnnotationInfo/gff3")
PEP_DIR = _p("/lustre{SORGHUM_PANGENOME_DIR}/AnnotationInfo/peptide")

GENE_FLANK = 5000  # bp to search for nearby genes


def revcomp(seq):
    comp = {"A": "T", "T": "A", "G": "C", "C": "G", "N": "N"}
    return "".join(comp.get(c, "N") for c in reversed(seq))


def load_kmers(path):
    """Load k-mer sequences from a text file, FASTA, or TSV."""
    seqs = set()
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith(">") or line.startswith("#"):
                continue
            seq = line.split()[0].upper()
            if all(c in "ACGT" for c in seq) and len(seq) >= 20:
                seqs.add(seq)
    return seqs


def scan_genome(genome_seq, query_fwd, query_rc, kmer_len):
    """
    Single-pass scan: slide a window across the genome and check membership
    in the query sets. Returns dict of matched kmer -> list of (pos, strand).
    """
    hits = defaultdict(list)
    n = len(genome_seq)
    for i in range(n - kmer_len + 1):
        window = genome_seq[i : i + kmer_len]
        if window in query_fwd:
            hits[window].append((i + 1, "+"))
        elif window in query_rc:
            original = revcomp(window)
            hits[original].append((i + 1, "-"))
    return hits


def find_gff3(sample_name):
    """Find the GFF3 file for a sample by fuzzy matching on sample name."""
    candidates = glob.glob(os.path.join(GFF3_DIR, "*.gff3.gz"))
    sn = sample_name.lower()
    for f in candidates:
        fn = os.path.basename(f).lower()
        if sn in fn:
            return f
    return None


def find_pep(sample_name):
    """Find the peptide file for a sample by fuzzy matching on sample name."""
    candidates = glob.glob(os.path.join(PEP_DIR, "*.pep.all.fa.gz"))
    sn = sample_name.lower()
    for f in candidates:
        fn = os.path.basename(f).lower()
        if sn in fn:
            return f
    return None


def load_pep_lengths(pep_path):
    """Load protein lengths from a gzipped peptide FASTA."""
    lengths = {}
    if not pep_path:
        return lengths
    with gzip.open(pep_path, "rt") as fh:
        name = None
        seq_len = 0
        for line in fh:
            if line.startswith(">"):
                if name:
                    lengths[name] = seq_len
                name = line.strip()[1:].split()[0]
                seq_len = 0
            else:
                seq_len += len(line.strip())
        if name:
            lengths[name] = seq_len
    return lengths


def find_nearby_genes(gff3_path, pep_path, chrom, region_start, region_end, flank):
    """Find protein-coding genes within flank bp of a region."""
    if not gff3_path:
        return []

    pep_lens = load_pep_lengths(pep_path)
    search_start = region_start - flank
    search_end = region_end + flank

    genes = []
    with gzip.open(gff3_path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.strip().split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            if f[0] != chrom:
                continue

            gs, ge = int(f[3]), int(f[4])
            if ge < search_start or gs > search_end:
                continue

            attrs = {}
            for item in f[8].split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    attrs[k] = v

            biotype = attrs.get("biotype", "")
            if biotype != "protein_coding":
                continue

            name = attrs.get("Name", attrs.get("ID", ""))

            # Find protein length
            plen = 0
            for pname, pl in pep_lens.items():
                if name in pname:
                    plen = max(plen, pl)

            # Relation to region
            if gs <= region_end and ge >= region_start:
                relation = "overlapping"
                dist = 0
            else:
                dist = min(abs(gs - region_end), abs(ge - region_start))
                relation = "nearby"

            genes.append((dist, name, chrom, gs, ge, plen, relation))

    genes.sort()
    return genes


def main():
    parser = argparse.ArgumentParser(
        description="Map k-mer sequences to sorghum assemblies and find nearby genes"
    )
    parser.add_argument("kmers", help="File with k-mer sequences (one per line, FASTA, or TSV)")
    parser.add_argument("output_prefix", help="Prefix for output files")
    parser.add_argument("--padding", type=int, default=5000, help="Flanking bp for extraction (default: 5000)")
    args = parser.parse_args()

    # ------------------------------------------------------------------
    # Verify paths
    # ------------------------------------------------------------------
    for path, label in [(ASSEMBLY_DIR, "Assembly dir"), (GFF3_DIR, "GFF3 dir"), (PEP_DIR, "Peptide dir")]:
        if not os.path.isdir(path):
            print(f"ERROR: {label} not found: {path}", file=sys.stderr)
            sys.exit(1)

    # ------------------------------------------------------------------
    # Load k-mers
    # ------------------------------------------------------------------
    kmer_seqs = load_kmers(args.kmers)
    if not kmer_seqs:
        print("ERROR: No valid k-mer sequences found in input file.", file=sys.stderr)
        sys.exit(1)

    kmer_len = len(next(iter(kmer_seqs)))
    print(f"Loaded {len(kmer_seqs)} unique k-mers ({kmer_len} bp)")

    fwd_set = set(kmer_seqs)
    rc_set = set(revcomp(s) for s in kmer_seqs)
    rc_set -= fwd_set

    # ------------------------------------------------------------------
    # Discover assemblies
    # ------------------------------------------------------------------
    chroms = []
    for c in range(1, 11):
        chrom_dir = os.path.join(ASSEMBLY_DIR, f"chr{c}")
        if os.path.isdir(chrom_dir):
            chroms.append(str(c))

    first_dir = os.path.join(ASSEMBLY_DIR, f"chr{chroms[0]}")
    samples = sorted(
        f.rsplit(".", 1)[0]
        for f in os.listdir(first_dir)
        if f.endswith(".fa") or f.endswith(".fasta")
    )
    print(f"Found {len(samples)} assemblies across {len(chroms)} chromosomes")

    # ------------------------------------------------------------------
    # Search all assemblies
    # ------------------------------------------------------------------
    results = defaultdict(lambda: defaultdict(set))
    positions = defaultdict(lambda: defaultdict(list))

    for chrom in chroms:
        chrom_dir = os.path.join(ASSEMBLY_DIR, f"chr{chrom}")
        n_hits = 0

        for sample in samples:
            fa_path = os.path.join(chrom_dir, f"{sample}.fa")
            if not os.path.exists(fa_path):
                fa_path = os.path.join(chrom_dir, f"{sample}.fasta")
                if not os.path.exists(fa_path):
                    continue

            with open(fa_path) as fh:
                genome = "".join(
                    line.strip().upper() for line in fh if not line.startswith(">")
                )

            hits = scan_genome(genome, fwd_set, rc_set, kmer_len)
            if hits:
                for kmer, pos_list in hits.items():
                    results[sample][chrom].add(kmer)
                    for pos, strand in pos_list:
                        positions[sample][chrom].append((kmer, pos, strand))
                n_hits += 1

        print(f"  chr{chrom}: {n_hits} assemblies with hits")

    # ------------------------------------------------------------------
    # For each genome, pick the chromosome with the most matched k-mers
    # ------------------------------------------------------------------
    genome_summary = []

    for sample in samples:
        if sample not in results:
            genome_summary.append((sample, 0, ".", 0, 0))
            continue

        best_chrom = max(results[sample], key=lambda c: len(results[sample][c]))
        n_kmers = len(results[sample][best_chrom])
        pos_list = positions[sample][best_chrom]
        all_pos = [p for _, p, _ in pos_list]
        region_start = min(all_pos)
        region_end = max(all_pos) + kmer_len
        genome_summary.append((sample, n_kmers, best_chrom, region_start, region_end))

    genome_summary.sort(key=lambda x: -x[1])

    # ------------------------------------------------------------------
    # Find nearby genes for each genome with hits
    # ------------------------------------------------------------------
    print("\nSearching for nearby genes...")
    genome_genes = {}  # sample -> list of gene tuples

    for sample, n, chrom, rstart, rend in genome_summary:
        if n == 0:
            continue
        gff3_path = find_gff3(sample)
        pep_path = find_pep(sample)
        if gff3_path:
            genes = find_nearby_genes(gff3_path, pep_path, chrom, rstart, rend, GENE_FLANK)
            genome_genes[sample] = genes

    # ------------------------------------------------------------------
    # Output 1: Genome hits table
    # ------------------------------------------------------------------
    hits_path = f"{args.output_prefix}_genome_hits.tsv"
    with open(hits_path, "w") as out:
        out.write("sample\tn_kmers_matched\tn_kmers_total\tchromosome\tregion_start\tregion_end\tregion_width\tn_nearby_genes\n")
        for sample, n, chrom, rstart, rend in genome_summary:
            if n == 0:
                out.write(f"{sample}\t0\t{len(kmer_seqs)}\t.\t.\t.\t.\t0\n")
            else:
                width = rend - rstart
                n_genes = len(genome_genes.get(sample, []))
                out.write(f"{sample}\t{n}\t{len(kmer_seqs)}\t{chrom}\t{rstart}\t{rend}\t{width}\t{n_genes}\n")
    print(f"Saved: {hits_path}")

    # ------------------------------------------------------------------
    # Output 2: Nearby genes table
    # ------------------------------------------------------------------
    genes_path = f"{args.output_prefix}_nearby_genes.tsv"
    with open(genes_path, "w") as out:
        out.write("sample\tn_kmers_matched\tgene_id\tchromosome\tgene_start\tgene_end\tprotein_length_aa\trelation_to_kmers\tdistance_bp\n")
        for sample, n, chrom, rstart, rend in genome_summary:
            if n == 0 or sample not in genome_genes:
                continue
            for dist, name, gchrom, gs, ge, plen, relation in genome_genes[sample]:
                pstr = str(plen) if plen > 0 else "."
                out.write(f"{sample}\t{n}\t{name}\t{gchrom}\t{gs}\t{ge}\t{pstr}\t{relation}\t{dist}\n")
    print(f"Saved: {genes_path}")

    # ------------------------------------------------------------------
    # Output 3: Extract region from best genome
    # ------------------------------------------------------------------
    best_sample, best_n, best_chrom, best_start, best_end = genome_summary[0]

    if best_n == 0:
        print("WARNING: No k-mers matched any assembly. No region extracted.")
        return

    padding = args.padding
    extract_start = max(1, best_start - padding)
    extract_end = best_end + padding

    fa_path = os.path.join(ASSEMBLY_DIR, f"chr{best_chrom}", f"{best_sample}.fa")
    if not os.path.exists(fa_path):
        fa_path = os.path.join(ASSEMBLY_DIR, f"chr{best_chrom}", f"{best_sample}.fasta")

    with open(fa_path) as fh:
        genome = "".join(
            line.strip().upper() for line in fh if not line.startswith(">")
        )

    region_seq = genome[extract_start - 1 : extract_end]

    out_fa = f"{args.output_prefix}_best_region.fa"
    with open(out_fa, "w") as out:
        header = (
            f">{best_sample}_chr{best_chrom}:{extract_start}-{extract_end} "
            f"kmers={best_n}/{len(kmer_seqs)} "
            f"region={best_start}-{best_end} padding={padding}"
        )
        out.write(header + "\n")
        for i in range(0, len(region_seq), 80):
            out.write(region_seq[i : i + 80] + "\n")
    print(f"Saved: {out_fa}")

    # ------------------------------------------------------------------
    # Summary
    # ------------------------------------------------------------------
    n_with_hits = sum(1 for _, n, _, _, _ in genome_summary if n > 0)
    n_with_all = sum(1 for _, n, _, _, _ in genome_summary if n == len(kmer_seqs))

    print(f"\nSummary:")
    print(f"  K-mers searched: {len(kmer_seqs)}")
    print(f"  Assemblies with at least 1 hit: {n_with_hits}/{len(samples)}")
    print(f"  Assemblies with all k-mers: {n_with_all}/{len(samples)}")
    print(f"  Best genome: {best_sample} ({best_n}/{len(kmer_seqs)} k-mers on chr{best_chrom})")
    print(f"  Region: chr{best_chrom}:{best_start:,}-{best_end:,} ({best_end - best_start:,} bp)")
    print(f"  Extracted with {padding}bp padding: chr{best_chrom}:{extract_start:,}-{extract_end:,}")

    if best_sample in genome_genes and genome_genes[best_sample]:
        print(f"\n  Genes within {GENE_FLANK // 1000}kb in {best_sample}:")
        for dist, name, gchrom, gs, ge, plen, relation in genome_genes[best_sample]:
            pstr = f"{plen}aa" if plen > 0 else "n/a"
            dstr = "overlapping" if relation == "overlapping" else f"{dist:,}bp"
            print(f"    {name:40s} {gchrom}:{gs:>12,}-{ge:>12,}  {pstr:>7}  {dstr}")


if __name__ == "__main__":
    main()
