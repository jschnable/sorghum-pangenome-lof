"""Workflow B (v6) configuration. Single source of paths and thresholds.

Every threshold carries the decision ID that set it (logs/decisions.log); 'v5.4' / 'v4' = inherited unchanged from
that code (James is reviewing builder-made biological decisions, B-rev5-0, so nothing here should change without a
logged decision). The constant names used by the reused v5.4 modules (scripts/v54_reused/) are kept.
All writes must stay inside ROOT (configured via SORGHUM_DATA_DIR / SORGHUM_HPC_DIR).
"""
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
_REPO_ROOT = Path(__file__).resolve().parents[2]
if (_REPO_ROOT / 'paths.py').exists() and str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
try:
    from paths import DATA_DIR, HPC_DIR, MINIPROT_BIN, PANGENOME_DIR, data_path, hpc_path
except ImportError:
    DATA_DIR = Path(os.environ.get('SORGHUM_DATA_DIR', str(_REPO_ROOT / 'data'))).expanduser()
    HPC_DIR = Path(os.environ.get('SORGHUM_HPC_DIR', str(DATA_DIR / 'hpc'))).expanduser()
    PANGENOME_DIR = Path(os.environ.get('SORGHUM_PANGENOME_DIR', str(DATA_DIR / 'Common_Data' / 'SorghumPanGenome'))).expanduser()
    MINIPROT_BIN = os.environ.get('SORGHUM_MINIPROT', 'miniprot')
    data_path = lambda *parts: DATA_DIR.joinpath(*parts)
    hpc_path = lambda *parts: HPC_DIR.joinpath(*parts)

REMOTE_ROOT = hpc_path('lof_census_v6B').resolve()
ON_HCC = bool(os.environ.get('SLURM_JOB_ID')) or str(ROOT) == str(REMOTE_ROOT)
sys.path.insert(1, str(ROOT / 'scripts' / 'v54_reused'))

# ---------------------------------------------------------------- Workflow A
A_MANIFEST_SHA256 = '48ef7887ef3a04d187bdb748b9044710a38503567938ee93dbba46fabf684970'   # active v3.8 release (2026-12-02; legacy v3.7 was e16ed4a4...)
A_LOCAL = Path(os.environ.get('SORGHUM_A_LOCAL', str(data_path('comparative_v6', 'outputs_v3_8')))).expanduser()
A_DATA_LOCAL = data_path('comparative_v6', 'data', 'std')
V5_LOCAL = data_path('lof_census_v6B')

# ---------------------------------------------------------------- HCC inputs (read-only)
PG = str(PANGENOME_DIR)
MCD = PG + '/output/mc_assemblies'
KEYFILE = PG + '/keyfiles/assembly_keyfile.txt'
TAXONOMY = PG + '/keyfiles/assembly_taxonomy.tsv'
CHROMS = [str(i) for i in range(1, 11)]
V4_ANALYZE_R1 = str(hpc_path('v3_patch', 'lof_census', 'compute', 'v4', 'analyze_r1'))
V4_ASSEMBLY_QC = str(hpc_path('v3_patch', 'lof_census', 'compute', 'v2', 'gather_r1', 'assembly_stats.tsv'))
MINIPROT = MINIPROT_BIN
MINIPROT_N = 100   # B-rev5-16: max secondary alignments per query (v4/v5 used 20). The largest sorghum tandem array in A's
                   # GENESPACE output has 28 members and families also have dispersed copies; 100 keeps the syntenic copy and
                   # the absence-check candidates on the list for every array seen. Cost is small (output only).
MINIPROT_OPTS = f'-t 16 --outs=0.5 -p 0.5 -N {MINIPROT_N}'   # v4/v5 round-1 options except -N (B-rev5-16); b03 adds --gff
KMER_FULL = str(hpc_path('v4_patch', 'kmers_table_v4', 'kmers_table'))   # SPEC panel step: v4, 916 lines, MAC>=5
KMER_COLSRC = str(hpc_path('v4_patch', 'kmers_table_v4', 'column_sources.tsv'))
KMER_NAMES = KMER_FULL + '.names'   # C-1: the v4 column names and order; the r6 recount manifest must match them (b06_panel.py pack)
CALIBRATION_KEYS = str(hpc_path('v3_patch', 'paper_figures', 'section3', 'tan1_tan2', 'data', 'kmer_presence.tsv'))
PANEL_N = 916

# ---------------------------------------------------------------- v5.4 constants used by reused modules
K = 31                      # v5.4 k-mer length
LOST_FRAC = 0.10            # v5.4; used ONLY inside reused v5.4 helpers (event_effect labels); B LoF calls use no size cutoff (B-7)
JUNCTION_SHIFT = 12         # v5.4 walker junction repair; used for the intact test only, never to rule out an exact event (B-rev5-14)
EXT_NT = 3000               # v5.4: stop searched up to 3 kb past the alignment end; also the allele-test read-through tail
START_RESCUE_UP = 30        # v5.4 walker raw fact only; B start rescue is b_start.py
START_RESCUE_DOWN_FRAC = 0.10   # v5.4 walker raw fact only
START_MIN_IDENT = 0.70      # v5.4: start-codon alignment reliable if >=70% of the first 10 codons match (B-24b uses it)
NOVEL_INTRON_TOL = 3        # v5.4: alignment intron = template intron if within +-3 aa (B-5)
NOVEL_INTRON_MIN = 30       # v5.4: novel aligner intron >= 30 nt is noted
NOVEL_INTRON_SV_MIN = 500   # v5.4 structural class boundary (reused helpers only)
INFRAME_INS_LOF_AA = 50     # v5.4 (reused helpers only)
CANON_SPLICE = {('GT', 'AG'), ('GC', 'AG'), ('AT', 'AC')}   # v5.4 canonical splice pairs
INTACT_MIN_QCOV = 0.95      # v5.4 (reused classify only; B intact uses B_INTACT_MIN_COV)
EXT_TRIGGER_FRAC = 0.10     # v5.4 (reused helpers only)
GAP_NRUN = 100              # v4/v5.4: >=100 N = assembly gap (absent_gap, gap-in-gene gate)
SAME_POS_TOL = 0
HOMOPOLYMER_RUN = 5         # v5.4: run >= 5 = homopolymer context
HOMOPOLYMER_MAX_INDEL = 3   # v5.4: pure indels <= 3 nt need longer-allele homopolymer reconstruction
INDELPRONE_MAD = 3          # v5.4: error-prone assembly = fs_rate > median + 3 MAD (16/108); superseded by INDELPRONE_FIXED
INDELPRONE_FIXED = 0.10     # B-results-49 (James 2026-10-26): error-prone = v4 fs_rate > 0.10, the natural break (15/108; 0.0802 -> 0.1021 gap)
MIN_ASM_SUPPORT = 2         # v5.4
KMER_SUPPORT_LINES = 2      # v5.4 panel: >= 2 strict carrier lines (NOT YET to change, B-rev5-0)
KMER_SUPPORT_ILLUMINA_FS = 2    # v5.4 panel: >= 2 Illumina carriers for indels (NOT YET to change)
STRICT_HI, STRICT_LO = 0.70, 0.30   # v5.4 panel line call (NOT YET to change)
MIN_KMER_GROUPS = 3         # v5.4 panel (NOT YET to change)
CONC_FLOOR, NONCAR_CEIL = 0.50, 0.10   # v5.4 panel concordance gates (NOT YET to change, B-rev5-0)
CALLABLE_MIN = 0.50         # v5.4 panel
KMER_ALT_MAXLINES = 900     # B-13: ALT keys present in >= 900 of 916 lines dropped
MAX_CDS_ALIGN_DISTANCE_FRAC = 0.25   # v5.4: CDS alignment > 25% edits -> divergent_CDS_alignment
LOCAL_GENOMIC_PAD = 24      # SPEC / v5.4: 24-nt verification flanks
LOCAL_MAX_OTHER_EDITS = 7   # v5.4: <= 7 other edited bases inside the verification window
MAX_REPEAT_ASSEMBLIES = 2   # v5.4 panel k-mer local copy number
ALT_CONFLICT_FRACTION = 0.50   # v5.4 panel: putative noncarrier with ALT k-mers in >= 50% of groups -> uncertain
RELEASE_MANIFEST = 'MANIFEST_B_scripts.json'

# ---------------------------------------------------------------- v4 synteny constants (05_analyze.py, unchanged)
COPY_MIN_QCOV = 0.50        # v4: copy = hit with qcov >= 0.5 (also absence-check / tandem candidate floor, B-rev3-4)
COPY_MIN_SCORE = 0.50       # v4: copy AS >= 0.5 x syntenic AS
TANDEM_DIST = 200_000       # v4: tandem = within 200 kb (B-rev3-9 candidate window)
CLOSE_PARALOG_RATIO = 0.95  # v4 paralog-ambiguity ratio; column only since B-rev3-3
WINDOW_PAD = 250_000        # v4 window pad (also one-flank missing interval, B-11)
V4_MIN_ANCHORS = 3          # v4 05_analyze: window defined by >= 3 anchors; absence LoF for BTx623 genes requires it (B-rev5-15)

# ---------------------------------------------------------------- B rules (SPEC_B; decisions B-n)
B_INTACT_MIN_COV = 0.90      # SPEC: intact ORF covers >= 0.90 of the template
B_INSERTION_LOF_NT = 50      # SPEC: insertion >= 50 bp before the stop codon = LoF lesion
B_START_UTR_FLOOR = 210      # SPEC (James): upstream rescue window floor (spliced nt); flat 210 nt for consensus templates (Rev 3-5)
B_START_DOWN_KEEP = 0.70     # SPEC: downstream rescue ATG must keep >= 70% of ancestral protein
B_FLANK = 5000               # B-9: genomic flank extracted around each locus
B_FIRST_EXON_WINDOW = 20000  # B-rev8-12: the template first coding exon is searched up to 20 kb upstream of the first aligned base
B_FLANK_WALK = 5             # B-rev8-9: a missing flanking gene is replaced by the next BTx623 gene outward with a hit, up to 5 genes
B_TAIL_NT = 90               # B-rev5-15: 90-nt genomic tail appended to every extracted CDS (v5.4 extract.py) for read-through stops
B_UPSTREAM_MAX = 60000       # B-15: max upstream genomic extracted for 5' UTR projection
B_COMPENSATED_FS_NT = 30     # B-6 / A V35-4: frame restored within <= 30 nt with no stop = not a frameshift; > 30 nt (on the donor) = uncertain issue, LoF with another lesion (B-results-96 reverses B-rev8-2)
B_MISSING_FLANK_PAD = 20000  # B-11: pad around flanking-gene hits for missing-in-BTx623 intervals
B_COPY_INTACT_QCOV = 0.90    # B-12 (quick_intact column only)
B_SVHOLD_NT = 1000           # B-rev5-4 (superseded by B-rev6-1; no longer used)
B_SV_BLOCK_NT = 50           # B-rev6-1: an edit >= 50 nt over an exon boundary (or any edit covering a whole exon) triggers the exon sequence check
B_EXON_MAX_EDIT_FRAC = 0.10  # B-rev6-1: exon present = full-length alignment with <= 10% edits (>= 90% identity) in the carrier locus
# B-rev6-6 (James, final design): one-sided whole-gene absence genotyping (scripts/b_absence.py)
B_ABS_N_CONTROL = 40000       # random BTx623 31-mers tried as coverage controls (kept: single-copy in all 108 assemblies)
B_ABS_REPS = 20000            # null replicates per distinct intact allele (James: >= 20,000)
B_ABS_Q = 0.01                # B-rev8-14 (James): T_a = 1% lower quantile of the simulated seen-marker count (was 0.1%)
B_ABS_C0_OVERRIDE = 3.0       # B-rev8-14: James's choice (c0 = 3.0x; measured lowest line 2.52x); no line excluded
B_ABSENT_LIKE = ('absent', 'absent_gap', 'absent_present_elsewhere', 'absent_nosynteny')   # B-results-98: absent-type presence calls (absence candidates)
B_ABS_CONTROL_EVERY = 20     # B-rev8-15: ~1 in 20 headline units intact in all 108 assemblies become negative-control absence assays
B_ABS_SHARDS = 100            # absence-simulation array tasks
B_ABS_KMC_MIN_COUNT = 1       # One-sided absence markers and coverage controls
B_TWOSIDED_KMC_MIN_COUNT = 2  # E6: ALT and REF markers in two-sided assays
B_RULE_VERSION = 'v6B.2'      # hardcoded production rule version (B_FEATURES env-var toggle removed)
B_PRODUCTION_FEATURES = 'C,D12,D13,D14,ALLELE,DONORID,HITCHOICE'  # immutable record of active production rules
B_ABS_READ_LEN = {'Illumina': 150, 'Ultima': 272}   # Illumina 2x150 NovaSeq; Ultima median post-fastp mean read length of 67 counted libraries
B_D12_TOL_AA = 3             # B-rev6-7: D12 giant-intron excuse window (+-3 aa; was +-10)
B_EXON_DIVERGENT_COV = 0.50  # B-rev7-3/B-rev8-3: no >=90% DNA match -> the exon is READ from the carrier's own template alignment if that covers >= 50% of its codons (between the anchors); below that the exon is treated as absent
B_EXON_MIN_SEARCH = 20       # B-rev6-1: exons shorter than 20 nt cannot be searched reliably -> uncertain
B_EXON_RECIPROCAL_OVERLAP = 0.50   # B-rev5-6: rule-supported BTx623 exon = >= 50% reciprocal overlap with a placed rule-supported A exon
SEED = 20261025              # B-1
# ---------------------------------------------------------------- B-results (James 2026-10-26; logs/decisions.log B-results-n)
B_TANDEM_ARTIFACT_CDS_FRAC = 0.70   # B-results-4: an insertion_ge50 whose inserted sequence holds >= 70% of the gene's own CDS = tandem anchoring artifact
B_MISMATCHED_PAIRS = ('PI544069', 'PI656031', 'PI554648', 'PI533869')   # B-results-1: assembly != same-named panel line (mismatched_genotype)
B_FULL_LENGTH_ORF_FRAC = 0.90       # B-results-14 (builder): insertion_full_length_orf flag = own ORF >= 0.90 of the template (the B intact ORF bar)
B_RARE_ABSENCE_MAX = 2              # B-results-14: rare_absence flag = gene absent in 1-2 assemblies
B_GAP_EDIT_MODE = 'any_N'            # B-results-31: 'any_N' (any N in either allele, as approved) or 'carrier_N_ge_half' (open question)
B_MICRO_EXON_NT = 20               # B-results-68: a first coding exon <= 20 nt (miniprot cannot place it; the Claude r3 review's measure)
B_COMMON_CARRIERS = 20              # B-results-12: confirmation tables also report events with >= 20 carrier assemblies (background rate)
B_DIAMOND_DBSIZE = 12924930  # B-rev3-11: fixed DIAMOND --dbsize = residues of the BTx623 v5.1 primary proteome; same constant genome-wide
B_GUARD_ALIGNMENTS = 2000    # B-rev3-C runtime guard (REPORT only): distinct alignments per unit in b05
B_GUARD_SECONDS = 120        # B-rev3-C runtime guard (REPORT only): wall seconds per unit in b05
B_DIAMOND_THREADS = int(os.environ.get('SLURM_CPUS_PER_TASK', '1'))   # B-perf-2

def output(path):
    p = Path(path).resolve()
    if not p.is_relative_to(ROOT.resolve()):
        raise ValueError(f'Write outside lof_census_v6B refused: {p}')
    return p

def assemblies():
    return sorted(p.stem for p in Path(MCD, 'chr1').glob('*.fa'))

# ---------------------------------------------------------------- Slurm layer (B-rev9-4/5, B-rev10-11; engineering, not calling rules)
GATE_PARTITIONS = 'schnablelab,batch,guest'
GATE_POLL_S = 60          # gate polls sacct every 60 s
GATE_TIME = os.environ.get('B_GATE_TIME', '04:00:00')    # gate job time limit (covers a stage plus its retries; <=4h avoids maintenance reservation holds)
GATE_MEM = '1G'
GATE_RETRIES = 2          # TIMEOUT / OUT_OF_MEMORY retries per task (re-chains do not count); preemption uses --requeue
GATE_CMD_TRIES = 4        # sacct / sbatch / scancel attempts before the gate fails loudly
# Per-stage requests (b_genome_launch.sh / b_panel_chain.sh): miniprot 8 CPU 14G 1h (measured pilot peak 10.7 GB);
# db 4G 0.5h; analyze 8 CPU 4G 2h; plan 2G 0.5h; calls 4G 3h (192 shards); panel chain job 1G 0.5h; design 32G 2h;
# calibrate 4G 0.5h; counts 8G 1h; kidx 4G 4h; lookup 32G 2h; coverage 8G 1h; absence 8G 2h (array 1-B_ABS_SHARDS); panel 16G 2h.
