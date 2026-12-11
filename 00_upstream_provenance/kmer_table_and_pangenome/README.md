# K-mer GWAS Pangenome Mapping Pipeline for Sorghum


> **Correction (2026-10-24):** the "108 *S. bicolor* assemblies" wording below is inaccurate.
> Per SorghumBase, the graph holds 101 cultivated *S. bicolor*, 3 wild ssp. *verticilliflorum*
> (Sorghum353, PI329250, PI532566), 2 weedy ssp. *drummondii* (PI564085, PI595221), 1
> margaritiferum (IS19953) and 1 *S. purpureosericeum* (PI536008). See
> `../keyfiles/assembly_taxonomy.tsv`. The pipeline is unchanged.

## Overview

This pipeline maps 31-bp k-mers from GEMMA association output to the sorghum
pangenome graph and BTx623 reference genome, identifies pangenome-rescued
k-mers (those that can only be placed using the graph), and reports peaks
of significant association.

## Background

Standard k-mer GWAS maps k-mers to a linear reference genome. K-mers derived
from sequence absent in the reference (e.g., large insertions, divergent
haplotypes) cannot be placed and are lost. By mapping to a pangenome graph
built from 108 *Sorghum bicolor* assemblies, these k-mers can be recovered
and their approximate reference coordinates determined via surjection.

## Input requirements

**Association file**: Gzipped tab-separated GEMMA output with at minimum:
- `rs` column: k-mer identifier (format: `SEQUENCE_NUMBER`, e.g., `AACGTC...TGAC_443804`)
- `p_lrt` column: likelihood ratio test p-value

The k-mer sequence is extracted from the `rs` identifier (everything before
the last underscore).

**Expected k-mer count**: 1,000,001 (default GEMMA output). The pipeline
handles any number but significance thresholds assume this scale.

## Methods

### 1. K-mer extraction

K-mer identifiers are parsed from the GEMMA association file. The 31-bp
sequence is extracted from each identifier and written to FASTA format.

### 2. Bowtie2 alignment to BTx623 reference

K-mers are aligned to BTx623 JGI v5.1 using Bowtie2 v2.5 with stringent
parameters:

```
bowtie2 --very-sensitive --end-to-end --no-unal -k 10
```

**Filtering**: Only k-mers with perfect alignment (edit distance NM:i:0)
mapping to exactly one genomic location are retained. K-mers with mismatches
or multiple perfect hits are excluded.

### 3. Giraffe alignment to pangenome graph

The pangenome graph was constructed using Minigraph-Cactus (v3.0.1) from
108 *S. bicolor* assemblies. K-mers are aligned with vg Giraffe (v1.70.0)
using a custom minimizer index (k=15, w=5) built for short query sequences
(the default k=29 cannot effectively seed 31-bp k-mers).

```
vg giraffe -Z pangenome.d2.gbz -d pangenome.d2.dist \
    -m pangenome.k15.min -z pangenome.k15.zip \
    -f kmers.fa -o gam
```

Alignments are surjected to BTx623 reference coordinates:

```
vg surject -x pangenome.d2.gbz -s kmers.gam
```

**Filtering**: Only surjected alignments with MAPQ >= 30 are retained.

**Note on unsurjectable k-mers**: Approximately 5% of k-mers align
confidently in the pangenome graph (MAPQ >= 30 in the GAM) but cannot be
surjected to BTx623 coordinates. These are in sequence that exists only in
non-reference haplotypes with no nearby reference anchor (e.g., the interior
of large insertions). They are reported in the summary statistics but
excluded from positional outputs since they have no reference coordinate.
The saved GAM file (`<NAME>_kmers.gam`) can be used with `vg view -aj` to
identify which graph paths these k-mers align to for further investigation.

### 4. K-mer classification

- **Bowtie2-mapped**: Perfect unique hit on BTx623 reference
- **Pangenome-rescued**: Mapped by Giraffe (MAPQ >= 30) but NOT by Bowtie2
- **Unmapped**: Not placed by either method

Rescued k-mers derive from sequence present in non-reference haplotypes
that is absent or too divergent in BTx623 for Bowtie2 to align.

### 5. Peak calling

Significant k-mers (p < threshold, default 10^-8) are merged into peaks:
k-mers on the same chromosome within 1 Mb of each other are joined into
a single peak. For each peak, the pipeline reports the interval, k-mer
counts, most significant k-mer and its sequence, and rescued fraction.

### 6. Identifying which genomes carry rescued k-mer sequences

To determine which sorghum accessions carry a rescued k-mer haplotype:
1. Extract the k-mer FASTA sequences for rescued significant k-mers
2. Search each of the 108 per-chromosome assembly FASTAs
   (`output/mc_assemblies/chr{1..10}/`) for exact matches (forward or
   reverse complement)
3. This identifies which accessions share the non-reference haplotype

### 7. Candidate gene identification

Once k-mer positions are known (either direct Bowtie2 coordinates or
surjected pangenome coordinates):
1. For Bowtie2 k-mers: positions are direct BTx623 coordinates
2. For rescued k-mers: surjected coordinates indicate the nearest reference
   anchor, but the actual sequence may be in a structural variant. To find
   the true position, search the k-mer sequence in assemblies that carry it
   and cross-reference with that assembly's GFF3 annotation.
3. Query the BTx623 GFF3 and functional annotation file for genes within
   or near peaks
4. For rescued k-mers in SVs, also check non-reference assembly annotations
   (available in `AnnotationInfo/gff3/`) for genes at the actual k-mer
   position in those genomes

## Pangenome reference files

Located at: `/mnt/nrdstor/schnablelab/jschnable/reference_genomes/sorghum_pangenome_108/`

| File | Size | Description |
|------|------|-------------|
| `sorghum_pangenome.d2.gbz` | 3.8 GB | Distance-indexed GBZ graph |
| `sorghum_pangenome.d2.dist` | 4.3 GB | Distance index |
| `sorghum_pangenome.k15.min` | ~13 GB | Minimizer index (k=15, w=5) |
| `sorghum_pangenome.k15.zip` | ~1 GB | Zipcodes for minimizer index |
| `btx623_v5.fa` | ~730 MB | BTx623 JGI v5.1 reference FASTA |

The Bowtie2 index for BTx623 is built automatically on first run and cached
in the output directory.

## Software dependencies

| Software | Version | Purpose |
|----------|---------|---------|
| vg | 1.70.0 | Giraffe alignment, surjection |
| Bowtie2 | 2.5.x | Reference alignment |
| Python 3 | 3.9+ | Parsing, plotting |
| matplotlib | any | Manhattan plots |
| samtools | 1.23 | (optional, for downstream analysis) |

### First-time setup

If you don't have miniconda installed:

```bash
# Download and install miniconda to ~/miniconda3
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh -b -p ~/miniconda3
~/miniconda3/bin/conda init bash
# Log out and back in, then:
conda config --set solver libmamba
```

Create the `cactus-env` conda environment with vg and dependencies:

```bash
conda create -n cactus-env -c conda-forge -c bioconda \
    vg=1.70.0 samtools=1.23 matplotlib python=3.11 -y
```

Verify the installation:

```bash
conda activate cactus-env
vg version    # should show v1.70.0
python3 -c "import matplotlib; print(matplotlib.__version__)"
```

Bowtie2 is loaded as an HPC module (`module load bowtie/2.5`). If your
cluster doesn't have it as a module, install via conda:

```bash
conda install -n cactus-env -c bioconda bowtie2=2.5.4 -y
```

If installing bowtie2 into the conda environment, comment out the
`module load bowtie/2.5` line in `run_kmer_pipeline.sh`.

### Running the pipeline

The pipeline script activates `cactus-env` and loads bowtie2 automatically:

```bash
source ~/miniconda3/etc/profile.d/conda.sh
conda activate cactus-env
module load bowtie/2.5
```

## Usage

```bash
sbatch run_kmer_pipeline.sh <DATASET_NAME> <ASSOC_FILE> [P_THRESHOLD]
```

- `DATASET_NAME`: Short label for this analysis (used in output filenames)
- `ASSOC_FILE`: Path to gzipped GEMMA association file
- `P_THRESHOLD`: (optional) Significance threshold, default 1e-8

Output is written to `kmer_results_<DATASET_NAME>/` in the current directory.

### Example

```bash
sbatch run_kmer_pipeline.sh anthracnose_aug13 data/phenotype_value.assoc_13.txt.gz 1.17e-8
```

## Output files

All outputs are in `kmer_results_<DATASET_NAME>/`:

| File | Description |
|------|-------------|
| `<NAME>_all_mapped_kmers.tsv` | All mapped k-mers with positions and classification |
| `<NAME>_significant_kmers.tsv` | Only k-mers exceeding significance threshold |
| `<NAME>_manhattan.png` | Manhattan plot (blue=all, red=rescued significant) |
| `<NAME>_manhattan.pdf` | Manhattan plot (PDF) |
| `<NAME>_peaks.csv` | Peak summary with intervals, top k-mer, counts |
| `<NAME>_summary.txt` | Mapping statistics |
| `kmers.fa` | Extracted k-mer FASTA |

## Downstream: Mapping rescued k-mers to assemblies

After identifying peaks with rescued k-mers, use `map_rescued_to_assemblies.py`
to determine which sorghum genomes carry those k-mer sequences and where
they map.

### Prerequisites

Per-chromosome assembly FASTAs organized as:
```
mc_assemblies/
├── chr1/
│   ├── BTx623.fa
│   ├── Ji2731.fa
│   └── ...
├── chr2/
│   └── ...
└── chr10/
    └── ...
```

These are at `/lustre/work/schnablelab/jschnable/SorghumPanGenome/output/mc_assemblies/`
on the Schnable Lab HPC.

### Input

A text file with one k-mer sequence per line. Also accepts FASTA format or
tab-separated files (first column used). Lines starting with `>` or `#`
are skipped.

To create this from the pipeline output, extract rescued k-mer sequences
from a specific peak:

```bash
# Extract rescued k-mers from chr3 6.2-7.2 Mb peak
awk -F'\t' 'NR>1 && $6=="rescued" && $3=="3" && $4>=6200000 && $4<=7200000 {print $7}' \
    kmer_results_<NAME>/<NAME>_significant_kmers.tsv > my_peak_kmers.txt
```

### Usage

```bash
python3 map_rescued_to_assemblies.py <kmers.txt> <assembly_dir> <output_prefix> [--padding N]
```

Arguments:
- `kmers.txt`: File with k-mer sequences
- `assembly_dir`: Directory containing per-chromosome FASTAs
- `output_prefix`: Prefix for all output files
- `--padding`: Flanking bp for extracted region (default: 5000)

The script uses a single-pass sliding window approach: it builds a hash set
of all query k-mers (forward + reverse complement), then scans each genome
once, checking each window against the set. Runtime is O(genome_length) per
assembly regardless of the number of k-mers.

### Output

1. **`<prefix>_genome_hits.tsv`**: Per-genome summary showing how many k-mers
   each genome carries, the chromosome with the most hits, and the bounding
   region. Sorted by number of hits (most first). If k-mers match multiple
   chromosomes in one genome, only the chromosome with the most matches is
   reported.

2. **`<prefix>_best_region.fa`**: FASTA of the region containing all matched
   k-mers plus padding, extracted from whichever genome has the most matches.
   This can be used directly for BLAST, gene annotation lookup, or alignment.

### Workflow example

```bash
# 1. Run the pipeline
sbatch run_kmer_pipeline.sh anthracnose_813 assoc_13_838.gz 1.17e-8

# 2. Inspect peaks
cat kmer_results_anthracnose_813/anthracnose_813_peaks.csv

# 3. Extract rescued k-mer sequences from the top peak
awk -F'\t' 'NR>1 && $6=="rescued" && $3=="3" && $4>=6200000 && $4<=7200000 {print $7}' \
    kmer_results_anthracnose_813/anthracnose_813_significant_kmers.tsv > peak1_kmers.txt

# 4. Map to all assemblies
python3 map_rescued_to_assemblies.py peak1_kmers.txt \
    /lustre/work/schnablelab/jschnable/SorghumPanGenome/output/mc_assemblies \
    peak1_results

# 5. Check which genomes carry the k-mers
cat peak1_results_genome_hits.tsv

# 6. Best region FASTA is ready for annotation lookup
#    peak1_results_best_region.fa
```

### Identifying candidate genes

Use the genome_hits.tsv coordinates to look up genes in that assembly's
GFF3 annotation:

```bash
# Find genes overlapping the region in Ji2731
zcat AnnotationInfo/gff3/Sorghum_ji2731.CNA0019262.gff3.gz \
    | awk -F'\t' '$1=="3" && $3=="gene" && $4 <= END && $5 >= START'
```

Replace START/END with the region coordinates from genome_hits.tsv.
GFF3 and protein sequence files for all assemblies are available at:
- `AnnotationInfo/gff3/` — gene annotations
- `AnnotationInfo/peptide/` — protein sequences
- `AnnotationInfo/transcript/` — cDNA sequences

## Pangenome construction

The pangenome graph was built from 108 *S. bicolor* assemblies using
Minigraph-Cactus v3.0.1. BTx623 JGI v5.1 served as the reference.
Assemblies were sourced from SorghumBase
(`ftp.sorghumbase.org/release-current/fasta/`). The graph contains
10 chromosomes with a total length of 2.2 Gb (~3x the reference).

## Chromosome sizes (BTx623 JGI v5.1)

| Chr | Size (bp) |
|-----|-----------|
| 1 | 85,112,863 |
| 2 | 79,114,963 |
| 3 | 80,873,341 |
| 4 | 71,215,609 |
| 5 | 77,058,072 |
| 6 | 62,713,908 |
| 7 | 68,911,884 |
| 8 | 65,779,274 |
| 9 | 63,277,606 |
| 10 | 62,870,657 |

## Citation

If you use this pipeline, please cite:
- vg Giraffe: Sirén et al. (2021) *Nature Biotechnology*
- Minigraph-Cactus: Hickey et al. (2024) *Nature Biotechnology*
- Bowtie2: Langmead & Salzberg (2012) *Nature Methods*
- GEMMA: Zhou & Stephens (2012) *Nature Genetics*
