#!/usr/bin/env python3
"""Item 6 prep: LoF census v3.9 (results_C_v39) x frozen 659-line SG2021 leaf expression cohort.
Outputs (results/ and data/):
  data/expr.npz            line-mean log2(TPM+1) Y (659 x genes), line-mean TPM T, lines, genes, expr_source
  data/lesion_calls.npz    lesion x expression-line calls (1/0/NaN), lesion ids
  data/gene_calls.npz      gene-level pooled calls (1/0/NaN), gene ids, unit ids
  data/lesion_annot.tsv    per-lesion annotation (type, AF in 916 panel, mutant-mRNA NMD prediction, flags, BTx623 state)
  data/gene_annot.tsv      per-gene annotation
  data/regions.tsv         gene span +-10 kb (BTx623 v5.1) for control-variant extraction
  data/regions.bed         0-based sorted BED for bcftools extraction
  data/expr_lines.txt      exact 659-line order for bcftools -S
  results/line_overlap.tsv archived RNA genotype -> 916 panel mapping for the frozen 659-line cohort

Rules:
  - Always load fresh v3.8 census products (lof_lesion_table.tsv.gz, lof_gene_table.tsv.gz, lines.tsv).
  - Never copy stale C1 lesion/gene calls or annotations from v4_downstream.
  - Reuse only the frozen 659-line SG2021 leaf cohort (line_overlap.tsv, expr_lines.txt, archived expr.npz,
    and v4_downstream/paper_figures/trans_expr/data/expr_SG2021_leaf.npz for newly added v3.8 expressed genes).
"""
import os
import sys
from pathlib import Path
from shutil import copyfile
import numpy as np
import pandas as pd

_REPO_ROOT = Path(__file__).resolve().parents[3]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import EXPRESSION_DIR, data_path, ensure_lib_on_path

O = str(data_path('v5_downstream', 'lof_census_results', 'item6_expression'))
R = os.environ.get('ITEM6_CENSUS', str(data_path('lof_census_v6B', 'genome', 'results_C_v39')))
V4 = str(data_path('v4_downstream', 'lof_census_results', 'item6_expression'))
TE_NPZ = str(data_path('v4_downstream', 'paper_figures', 'trans_expr', 'data', 'expr_SG2021_leaf.npz'))
E = str(EXPRESSION_DIR)
MOD = str(data_path('comparative_v6', 'data', 'std'))

os.makedirs(f'{O}/data', exist_ok=True)
os.makedirs(f'{O}/results', exist_ok=True)

# ---------- 1. frozen 659-line cohort & census panel mapping ----------
ln = pd.read_csv(f'{R}/products/lines.tsv', sep='\t')
pan = ln[ln.source.isin(['panel_only', 'merged', 'mismatched_reseq'])].copy()
assert pan.panel_name.is_unique and pan.column.is_unique, 'panel_name and census column must be unique'
col_of = dict(zip(pan.panel_name, pan.column))
assert len(col_of) == 916, f'Expected 916 panel lines, got {len(col_of)}'

# Copy only the frozen cohort line mapping & line order from v4_downstream archive
copyfile(f'{V4}/results/line_overlap.tsv', f'{O}/results/line_overlap.tsv')
copyfile(f'{V4}/data/expr_lines.txt', f'{O}/data/expr_lines.txt')
lo = pd.read_csv(f'{O}/results/line_overlap.tsv', sep='\t')

with np.load(f'{V4}/data/expr.npz', allow_pickle=True) as ez_arch:
    lines = [str(x) for x in ez_arch['lines']]
    arch_genes = [str(g) for g in ez_arch['genes']]
    Y_arch = ez_arch['Y'].astype(np.float32)
    T_arch = ez_arch['T'].astype(np.float32)
with np.load(TE_NPZ, allow_pickle=True) as te_arch:
    te_lines = [str(x) for x in te_arch['lines']]
    te_genes = [str(g) for g in te_arch['genes']]
    Y_te = te_arch['Y'].astype(np.float32)

lines_txt = [l.strip() for l in open(f'{O}/data/expr_lines.txt') if l.strip()]
assert len(lines) == 659 and len(set(lines)) == 659, 'Expected 659 distinct expression lines'
assert lines == lines_txt, 'expr_lines.txt differs from archived expr.npz line order'
assert te_lines == lines, 'line order differs from trans_expr archive'
assert all(l in col_of for l in lines), 'some expression lines missing from v3.8 lines.tsv'

# ---------- 2. fresh v3.8 census tables ----------
L = pd.read_csv(f'{R}/products/lof_lesion_table.tsv.gz', sep='\t', low_memory=False)
Gt = pd.read_csv(f'{R}/products/lof_gene_table.tsv.gz', sep='\t', low_memory=False)
L = L[L.gene.astype(str).str.startswith('Sobic.')].reset_index(drop=True)
Gt = Gt[Gt.gene.astype(str).str.startswith('Sobic.')].reset_index(drop=True)
assert L.lesion_id.is_unique, 'duplicate lesion_id in v3.9 lesion table'
assert Gt.unit.is_unique and Gt[Gt.call_scope == 'lof_calls'].gene.is_unique, 'duplicate unit or lof_calls gene in v3.9 gene table'

# ---------- 3. expression matrix for v3.8 census genes on exact 659 lines ----------
KNOWN_GENES = {'Sobic.001G398100', 'Sobic.004G280800', 'Sobic.004G236000', 'Sobic.002G076600'}
needed_genes = sorted(set(L.gene) | set(Gt.gene) | KNOWN_GENES)
arch_idx = {g: i for i, g in enumerate(arch_genes)}
te_idx = {g: i for i, g in enumerate(te_genes)}

genes = []
y_cols = []
t_cols = []
sources = []
aug_genes = []

for g in needed_genes:
    if g in arch_idx:
        i = arch_idx[g]
        genes.append(g)
        y_cols.append(Y_arch[:, i])
        t_cols.append(T_arch[:, i])
        sources.append('archived_expr_npz')
    elif g in te_idx:
        aug_genes.append(g)

# For newly added v3.8 expressed genes from trans_expr archive:
# Y is exact float32 from the identical 659-line archive; T is 2**Y - 1 for single-sample lines,
# and exact arithmetic mean TPM from gene_tpm.csv.gz for replicated lines (PI276837 n=2, PI564163 n=7)
# where raw Y matches archived Y identically.
rep_t_map = {}
if aug_genes:
    rep_lines = set(lo.groupby('panel_line')['n_samples'].sum().loc[lambda s: s > 1].index)
    meta_path = Path(E) / 'sample_metadata.tsv'
    tpm_path = Path(E) / 'gene_tpm.csv.gz'
    if rep_lines and meta_path.exists() and tpm_path.exists():
        meta = pd.read_csv(meta_path, sep='\t').fillna({'treatment': ''})
        m = meta[(meta.experiment == 'SG2021') & (meta.tissue == 'leaf') & (meta.treatment == '')].copy()
        lo_rep = lo[lo.panel_line.isin(rep_lines)][['rna_genotype', 'panel_line']].dropna()
        m = m.merge(lo_rep, left_on='genotype', right_on='rna_genotype')
        hdr = pd.read_csv(tpm_path, nrows=0).columns
        m = m[m.sample_id.isin(hdr)]
        if len(m):
            aug_set = set(aug_genes)
            chunks = []
            for ch in pd.read_csv(tpm_path, index_col=0, usecols=[hdr[0], *m.sample_id.tolist()], chunksize=4096):
                sub = ch.loc[ch.index.isin(aug_set)]
                if len(sub):
                    chunks.append(sub)
            if chunks:
                raw = pd.concat(chunks).loc[aug_genes, m.sample_id].T
                raw_y = np.log2(raw + 1.0).groupby(m.panel_line.values).mean()
                raw_t = raw.groupby(m.panel_line.values).mean()
                for rl in sorted(rep_lines):
                    if rl in raw_y.index:
                        li = lines.index(rl)
                        y_arch_vec = np.array([Y_te[li, te_idx[g]] for g in aug_genes], dtype=np.float32)
                        if np.array_equal(y_arch_vec, raw_y.loc[rl, aug_genes].values.astype(np.float32)):
                            rep_t_map[rl] = raw_t.loc[rl, aug_genes].values.astype(np.float32)

    for gi_aug, g in enumerate(aug_genes):
        yv = Y_te[:, te_idx[g]]
        tv = np.maximum(0.0, np.power(2.0, yv.astype(np.float64)) - 1.0).astype(np.float32)
        for rl, tvec in rep_t_map.items():
            tv[lines.index(rl)] = tvec[gi_aug]
        genes.append(g)
        y_cols.append(yv)
        t_cols.append(tv)
        sources.append('trans_expr_augmented')

# Sort genes deterministically
order = np.argsort(genes)
genes = [genes[i] for i in order]
Y_mat = np.column_stack([y_cols[i] for i in order]).astype(np.float32)
T_mat = np.column_stack([t_cols[i] for i in order]).astype(np.float32)
expr_source = np.array([sources[i] for i in order])

np.savez_compressed(
    f'{O}/data/expr.npz',
    Y=Y_mat,
    T=T_mat,
    lines=np.array(lines),
    genes=np.array(genes),
    expr_source=expr_source,
)
print(f'Frozen 659-line SG2021 cohort: {len(genes)} census genes in expr.npz '
      f'({sum(s == "archived_expr_npz" for s in sources)} archived, '
      f'{sum(s == "trans_expr_augmented" for s in sources)} augmented from trans_expr; '
      f'exact rep TPM verified for {sorted(rep_t_map)}); '
      f'{len(needed_genes) - len(genes)} unexpressed/absent from archives')

# ---------- 4. fresh v3.8 calls subsetted to 659 lines ----------
cols = [col_of[l] for l in lines]
lc = L[cols].apply(pd.to_numeric, errors='coerce').values.astype(np.float32)
gc = Gt[cols].apply(pd.to_numeric, errors='coerce').values.astype(np.float32)
for name, arr in (('lesion_calls', lc), ('gene_calls', gc)):
    fin = arr[np.isfinite(arr)]
    assert np.all((fin == 0.0) | (fin == 1.0)), f'{name} contains values outside {{0, 1, NaN}}'

np.savez_compressed(f'{O}/data/lesion_calls.npz', X=lc, ids=L.lesion_id.values, lines=np.array(lines))
np.savez_compressed(f'{O}/data/gene_calls.npz', X=gc, ids=Gt.gene.values, units=Gt.unit.values, lines=np.array(lines))

pcols = [col_of[l] for l in sorted(col_of)]
P = L[pcols].apply(pd.to_numeric, errors='coerce').values
PG = Gt[pcols].apply(pd.to_numeric, errors='coerce').values

# ---------- 5. mutant-mRNA NMD prediction ----------
mods = pd.read_csv(f'{MOD}/Sbicolor.models.tsv', sep='\t').set_index('gene')


def fasta(f):
    d = {}
    k = None
    with open(f) as fh:
        for line in fh:
            if line[0] == '>':
                k = line[1:].split()[0]
                d[k] = []
            else:
                d[k].append(line.strip())
    return {k: ''.join(v) for k, v in d.items()}


tx = fasta(f'{MOD}/Sbicolor.tx.fa')
pep = fasta(f'{MOD}/Sbicolor.pep.fa')
STOP = {'TAA', 'TAG', 'TGA'}
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def parsed_exons(gm):
    ex = sorted(tuple(map(int, e.split('-'))) for e in gm.exons.split(','))
    return ex[::-1] if gm.strand == '-' else ex


def last_junction(gm):
    ex = parsed_exons(gm)
    if len(ex) == 1:
        return None
    # ex is in transcript order; last exon is ex[-1]
    a, b = ex[-1]
    return int(gm.tx_len) - (b - a + 1)


def genomic_to_tx_interval(gm, pos0, ref_nt):
    """Map 0-based half-open genomic interval [pos0, pos0 + ref_nt) onto transcript coordinates
    [edit_start, edit_end) if wholly contained in a single exon (or at an internal insertion gap)."""
    ex = parsed_exons(gm)
    acc = 0
    g_start = int(pos0)
    g_end = g_start + int(ref_nt)
    for a, b in ex:
        # 1-based inclusive [a, b] -> 0-based half-open [a - 1, b)
        ex0, ex1 = a - 1, b
        if ref_nt == 0:
            # Insertion gap [g_start, g_start): strictly inside or at valid exon boundary
            if ex0 <= g_start <= ex1:
                if gm.strand == '+':
                    pos_tx = acc + (g_start - ex0)
                else:
                    pos_tx = acc + (ex1 - g_start)
                return pos_tx, pos_tx
        else:
            if ex0 <= g_start and g_end <= ex1:
                if gm.strand == '+':
                    return acc + (g_start - ex0), acc + (g_end - ex0)
                else:
                    return acc + (ex1 - g_end), acc + (ex1 - g_start)
        acc += (b - a + 1)
    return None


def nmd(r):
    """Returns (ptc_tx_offset, last_junction_tx_offset, nmd_call, nmd_coord_basis).
    For frameshifts, coordinates are on the reconstructed mutant mRNA (ptc_mut vs lj_mut)."""
    if r.lesion_type not in ('stop_gained', 'frameshift', 'splice_site', 'exon_deletion', 'insertion_ge50', 'start_lost'):
        return np.nan, np.nan, 'na_gene_absent', 'na'
    if r.gene not in mods.index or pd.isna(r.q_aa):
        return np.nan, np.nan, 'na_no_model', 'na'
    gm = mods.loc[r.gene]
    plen = len(pep.get(r.gene, '').rstrip('*'))
    if abs(plen - r.template_len_aa) > 1:
        return np.nan, np.nan, 'na_template_not_v51', 'na'
    lj = last_junction(gm)
    off = int(gm.cds_tx_offset)
    p = off + 3 * int(r.q_aa)
    if r.lesion_type in ('splice_site', 'exon_deletion', 'insertion_ge50', 'start_lost'):
        if lj is None:
            return np.nan, np.nan, 'single_exon', 'q_aa_non_ptc'
        return p, lj, ('lesion_upstream_of_last_junction' if p < lj - 50 else 'lesion_in_last_exon_or_50nt'), 'q_aa_non_ptc'

    s = tx.get(r.gene)
    if not s:
        return np.nan, np.nan, 'na_no_model', 'na'

    if r.lesion_type == 'stop_gained':
        if lj is None:
            return p, np.nan, 'single_exon', 'q_aa_stop_gained'
        return p, lj, ('NMD' if p < lj - 50 else 'escape_last_exon_or_50nt'), 'q_aa_stop_gained'

    # Frameshift: reconstruct mutant mRNA and shift last exon-exon junction consistently
    ref_nt = int(r.ref_nt)
    alt_nt = int(r.alt_nt)
    ref_raw = '' if pd.isna(r.ref) else str(r.ref).upper().strip()
    alt_raw = '' if pd.isna(r.alt) else str(r.alt).upper().strip()
    ref_trunc = ('...[' in ref_raw) or (ref_nt > 0 and len(ref_raw) != ref_nt)
    alt_trunc = ('...[' in alt_raw) or (alt_nt > 0 and len(alt_raw) != alt_nt)

    if gm.strand == '+':
        ref_tx = '' if ref_trunc else ref_raw
        alt_tx = ('N' * alt_nt) if alt_trunc else alt_raw
    else:
        ref_tx = '' if ref_trunc else revcomp(ref_raw)
        alt_tx = ('N' * alt_nt) if alt_trunc else revcomp(alt_raw)

    edit_span = None
    coord_basis = 'approx_q_aa_fallback'
    if str(r.donor) == 'BTx623' and pd.notna(r.pos0):
        cand = genomic_to_tx_interval(gm, int(r.pos0), ref_nt)
        if cand is not None:
            es, ee = cand
            if ref_nt > 0 and not ref_trunc:
                if 0 <= es <= ee <= len(s) and s[es:ee] == ref_tx:
                    edit_span = (es, ee)
                    coord_basis = 'exact_btx623_edit'
            elif ref_nt == 0:
                # Insertion has empty REF; verify genomic anchor agrees with q_aa codon neighborhood
                if abs(es - p) <= 6:
                    edit_span = (es, ee)
                    coord_basis = 'exact_btx623_edit'

    if edit_span is None:
        es = min(max(p, off), len(s))
        ee = min(len(s), es + ref_nt)
        edit_span = (es, ee)
        coord_basis = 'approx_q_aa_fallback'

    if alt_trunc:
        coord_basis += '_N_alt'

    es, ee = edit_span
    if es < off < ee:
        return np.nan, (lj if lj is not None else np.nan), 'frameshift_cds_start_disrupted', coord_basis

    s_mut = s[:es] + alt_tx + s[ee:]
    d_ex = len(alt_tx) - (ee - es)

    if lj is None:
        lj_mut = None
    elif (es < lj < ee) or (es == ee == lj):
        return np.nan, lj, 'junction_disrupted_or_unresolved', coord_basis
    elif ee <= lj:
        lj_mut = lj + d_ex
    else:
        lj_mut = lj

    # Start in-frame scan at the affected codon (in the validated CDS frame starting at off)
    q = max(off, off + 3 * ((es - off) // 3))
    ptc_mut = None
    saw_ambig = False
    while q + 3 <= len(s_mut):
        cod = s_mut[q:q + 3]
        if 'N' in cod:
            saw_ambig = True
        if cod in STOP:
            ptc_mut = q
            break
        q += 3
    if saw_ambig:
        coord_basis += '_ambig_codon'
    if ptc_mut is None:
        return np.nan, (lj_mut if lj_mut is not None else np.nan), 'frameshift_no_stop_in_tx', coord_basis
    if lj_mut is None:
        return ptc_mut, np.nan, 'single_exon', coord_basis
    return ptc_mut, lj_mut, ('NMD' if ptc_mut < lj_mut - 50 else 'escape_last_exon_or_50nt'), coord_basis


nm = L.apply(nmd, axis=1, result_type='expand')
nm.columns = ['ptc_tx_offset', 'last_junction_tx_offset', 'nmd_call', 'nmd_coord_basis']

# ---------- 6. annotation ----------
A = L[['lesion_id', 'gene', 'unit', 'call_scope', 'template_basis', 'lesion_type', 'q_aa', 'template_len_aa', 'position_pct', 'terminal_5pct',
       'chr', 'pos0', 'donor', 'molecular_operation', 'ref_nt', 'alt_nt', 'homopolymer_status', 'hp_long', 'homopolymer_indel',
       'hp_panel_supported_this_lesion', 'ep_panel_supported_this_lesion', 'error_prone_only_indel', 'rows_rare_absence',
       'rows_insertion_full_length_orf', 'rows_suspicious_no_event', 'rows_single_assembly_unobserved_in_panel',
       'rows_lesion_upstream_of_rescued_start', 'rows_intact_paralog_in_locus', 'n_carriers', 'BTx623']].copy()
A = A.rename(columns={'BTx623': 'BTx623_assembly_call'})
A['panel_n1'] = (P == 1).sum(axis=1)
A['panel_n0'] = (P == 0).sum(axis=1)
A['panel_carrier_freq'] = A.panel_n1 / np.maximum(A.panel_n1 + A.panel_n0, 1)
A = pd.concat([A, nm], axis=1)
A.to_csv(f'{O}/data/lesion_annot.tsv', sep='\t', index=False)
print('v3.8 mapped lesions:', len(A), 'genes:', len(Gt))
print(A.nmd_call.value_counts().to_string())
print('Frameshift NMD basis:\n' + A[A.lesion_type == 'frameshift'].nmd_coord_basis.value_counts().to_string())

GA = Gt[['gene', 'unit', 'call_scope', 'template_basis', 'n_lesions', 'lesion_types', 'BTx623']].rename(
    columns={'BTx623': 'BTx623_assembly_call'}).copy()
GA['panel_n1'] = (PG == 1).sum(axis=1)
GA['panel_n0'] = (PG == 0).sum(axis=1)
GA['panel_carrier_freq'] = GA.panel_n1 / np.maximum(GA.panel_n1 + GA.panel_n0, 1)
GA.to_csv(f'{O}/data/gene_annot.tsv', sep='\t', index=False)

# ---------- 7. regions for controls (BTx623 v5.1 gene span +-10 kb) ----------
rg = mods.loc[[g for g in genes if g in mods.index], ['chr', 'gene_start', 'gene_end', 'strand']].copy()
rg['start'] = (rg.gene_start - 10000).clip(lower=1)
rg['end'] = rg.gene_end + 10000
rg_out = rg[['chr', 'start', 'end']].reset_index()
rg_out.to_csv(f'{O}/data/regions.tsv', sep='\t', index=False)
rg_out[['chr', 'start', 'end']].assign(start=lambda d: d.start - 1).sort_values(['chr', 'start']).to_csv(
    f'{O}/data/regions.bed', sep='\t', header=False, index=False
)

# ---------- 8. optional PANICLE cohort model (replaces 01b_panicle.py) ----------
if '--build-panicle-model' in sys.argv[1:]:
    ensure_lib_on_path()
    from lmm_panicle import save_cohort_model
    if len(lines) != 659 or len(set(lines)) != 659:
        raise ValueError('Expected exactly 659 distinct SG2021 expression lines')
    pheno_cohort = Path(O) / 'data' / 'sg2021_panicle_cohort.tsv'
    pd.DataFrame({'genotype': lines, 'SG2021_leaf': 1}).to_csv(pheno_cohort, sep='\t', index=False)
    save_cohort_model(pheno_cohort, Path(O) / 'data' / 'panicle_model.npz', verify_full='--verify-full' in sys.argv[1:])
