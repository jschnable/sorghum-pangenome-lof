#!/usr/bin/env python3
"""Re-derive the gene x line table from the lesion x line table (B-results-93/94, James 2026-10-27; rows = lesions = sites).

Collapse rule per unit and line column: 1 if any kept lesion row is 1; 0 if >= 1 kept row is 0 and none is 1; NA otherwise
(cells coded 1 / 0 / -1 the maximum over the rows is exactly this rule). Filters select the lesion rows first.
C-9 (James, review C fix 1; gene level unchanged = B-results-60): the rows collapsed are each lesion's B-results-60 cells
(gene_level_cells: b_panel_lib.pool over the row's supported_assays from the results' assay_calls.npy, assembly fill as in the
lesion table), not the lesion table's own cells, so the gene table pools the unit's supported assays whatever the lesion rule.
The lesion table must sit in <results>/products/ (assay_calls.npy, assay_rows.json, panel_names.json, products/lines.tsv).
Usage: b13_recollapse.py <products>/lof_lesion_table.tsv.gz <out.tsv.gz> [--drop-types a,b] [--pct-min X --pct-max Y]
       [--drop-terminal-5pct] [--drop-flags col,col] [--scopes lof_calls,...]
Lesion rows whose position percentile is NA (gene_absent) are kept by --pct-min / --pct-max / --drop-terminal-5pct.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd

# leading (metadata) columns of the lesion table; every other column is a line column
META = ['lesion_id', 'member_event_ids', 'n_members', 'site', 'gene', 'unit', 'call_scope', 'template_basis', 'lesion_type', 'q_aa', 'template_len_aa', 'position_pct', 'terminal_5pct',
        'frac_protein_after', 'chr', 'pos0', 'pos0_max', 'donor', 'donor_strand', 'ref', 'alt', 'ref_nt', 'alt_nt', 'molecular_operation', 'homopolymer_status',
        'hp_long', 'error_prone_origin_only', 'error_prone_only_indel', 'homopolymer_indel', 'majority_event', 'event_flags',
        'n_carriers', 'n_carriers_nonprone', 'single_assembly', 'carriers', 'carriers_called_LoF', 'carriers_not_LoF',
        'n_asm_noncarriers', 'n_asm_uncertain', 'n_asm_unverified', 'n_LoF_rows_citing', 'supported_assays', 'n_supported_assays',
        'n_panel_ALT', 'n_panel_REF', 'n_panel_NA', 'n_1', 'n_0', 'n_NA',
        'hp_panel_supported_this_lesion', 'ep_panel_supported_this_lesion',
        'rows_downstream_met_keeps_ge70', 'rows_intact_paralog_in_locus', 'rows_tandem_array_005G1926_1932', 'rows_insertion_full_length_orf',
        'rows_suspicious_no_event', 'rows_single_assembly_unobserved_in_panel', 'rows_rare_absence', 'rows_lesion_upstream_of_rescued_start',
        'rows_reported_separately']
GENE_META = ['gene', 'unit', 'call_scope', 'template_basis', 'n_lesions', 'lesion_types', 'n_1', 'n_0', 'n_NA']

def read_lesions(path):
    df = pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False)
    lines = [c for c in df.columns if c not in META]
    m = df[lines].replace({'1': 1, '0': 0, 'NA': -1}).to_numpy(dtype=np.int8)
    return df[[c for c in META if c in df.columns]].copy(), lines, m

def select(meta, drop_types=(), pct_min=None, pct_max=None, drop_terminal_5pct=False, drop_flags=(), scopes=None):
    keep = np.ones(len(meta), bool)
    if drop_types:
        keep &= ~meta['lesion_type'].isin(drop_types).to_numpy()
    pct = pd.to_numeric(meta['position_pct'], errors='coerce').to_numpy()
    if pct_min is not None:
        keep &= np.isnan(pct) | (pct >= pct_min)
    if pct_max is not None:
        keep &= np.isnan(pct) | (pct <= pct_max)
    if drop_terminal_5pct:
        keep &= meta['terminal_5pct'].astype(str).to_numpy() != '1'
    for f in drop_flags:
        v = meta[f].astype(str)
        keep &= ~((v != '') & (v != '0')).to_numpy()
    if scopes:
        keep &= meta['call_scope'].isin(scopes).to_numpy()
    return keep

def gene_level_cells(res, meta, lines, m):
    """C-9: per lesion row, the B-results-60 cells for the gene table. Panel cells = b_panel_lib.pool over the row's
    supported_assays (assay_calls.npy rows); merged columns = that pooled call when callable, else the lesion table cell (the
    assembly fill: a pooled NA is NA under either lesion rule, so the table cell there is the assembly's); assembly columns =
    the table cell. Returns (cells over lines, pooled panel cells over panel_names)."""
    import b_panel_lib as PL
    res = Path(res)
    calls = np.load(res / 'assay_calls.npy', mmap_mode='r'); ri = {a: i for i, a in enumerate(json.load(open(res / 'assay_rows.json')))}
    panel = json.load(open(res / 'panel_names.json')); pidx = {p: j for j, p in enumerate(panel)}
    P = np.full((len(meta), len(panel)), -1, np.int8)
    for i, sa in enumerate(meta['supported_assays']):
        P[i] = PL.pool(np.asarray(calls[sorted(ri[a] for a in str(sa).split(',') if a)]), len(panel))
    L = pd.read_csv(res / 'products' / 'lines.tsv', sep='\t', dtype=str, keep_default_na=False)
    if list(L.column) != list(lines):
        raise SystemExit('products/lines.tsv does not match the lesion table columns')
    g = np.array(m, dtype=np.int8, copy=True)
    for k, (src, pn) in enumerate(zip(L.source, L.panel_name)):
        if src in ('panel_only', 'mismatched_reseq'):
            g[:, k] = P[:, pidx[pn]]
        elif src == 'merged':
            pv = P[:, pidx[pn]]; g[:, k] = np.where(pv >= 0, pv, g[:, k])
    return g, P

def collapse(meta, lines, m, keep=None):
    if keep is not None:
        meta = meta[keep]; m = m[keep]
    rows = []; vals = []
    for unit, idx in meta.groupby('unit', sort=True).indices.items():
        sub = meta.iloc[idx]; v = m[idx].max(axis=0)
        rows.append(dict(gene=sub['gene'].iloc[0], unit=unit, call_scope=sub['call_scope'].iloc[0], template_basis=sub['template_basis'].iloc[0],
                         n_lesions=len(idx), lesion_types=','.join(sorted(set(sub['lesion_type']))),
                         n_1=int((v == 1).sum()), n_0=int((v == 0).sum()), n_NA=int((v < 0).sum())))
        vals.append(v)
    g = pd.DataFrame(rows, columns=GENE_META)
    gm = np.array(vals, dtype=np.int8).reshape((-1, len(lines)))
    return g, gm

def write(g, lines, gm, path):
    cells = pd.DataFrame(np.where(gm == 1, '1', np.where(gm == 0, '0', 'NA')), columns=lines)
    pd.concat([g.reset_index(drop=True), cells], axis=1).to_csv(path, sep='\t', index=False)

if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('lesion_table'); p.add_argument('out')
    p.add_argument('--drop-types', default=''); p.add_argument('--pct-min', type=float); p.add_argument('--pct-max', type=float)
    p.add_argument('--drop-terminal-5pct', action='store_true'); p.add_argument('--drop-flags', default=''); p.add_argument('--scopes', default='')
    a = p.parse_args()
    meta, lines, m = read_lesions(a.lesion_table)
    m, _ = gene_level_cells(Path(a.lesion_table).resolve().parent.parent, meta, lines, m)   # C-9: B-results-60 cells
    keep = select(meta, [x for x in a.drop_types.split(',') if x], a.pct_min, a.pct_max, a.drop_terminal_5pct,
                  [x for x in a.drop_flags.split(',') if x], [x for x in a.scopes.split(',') if x] or None)
    g, gm = collapse(meta, lines, m, keep)
    write(g, lines, gm, a.out)
    print(f'{int(keep.sum())}/{len(keep)} lesion rows kept; {len(g)} units; {int((gm == 1).sum())} cells = 1')
