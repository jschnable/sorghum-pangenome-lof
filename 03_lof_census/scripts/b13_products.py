#!/usr/bin/env python3
"""Final product tables from a finished results directory (B-results-93, James 2026-10-27). Post-processing only: reads
<results> (and, for the per-event assembly noncarrier lists, the run copy named in <results>/README.md) and writes
<results>/products/: lof_lesion_table.tsv.gz, lof_gene_table.tsv.gz, lines.tsv, matched_concordance.tsv,
matched_disagreements.tsv.gz, terminal_5pct_sensitivity.tsv, compare_panel_gene_matrix_v4.tsv, checks.tsv,
lesion_position_kde_{panel_supported,all_events}.{png,pdf,tsv}, README.md.
Usage: b13_products.py [results] [--run <local run copy>]
"""
import argparse
import collections
import glob
import gzip
import json
import re
from pathlib import Path
import numpy as np
import pandas as pd
import b13_recollapse as RC
import b_lesions as BL
import b_panel_lib as PL

LOF_ROW_FLAGS = ['downstream_met_keeps_ge70', 'intact_paralog_in_locus', 'tandem_array_005G1926_1932', 'insertion_full_length_orf', 'suspicious_no_event',
                 'single_assembly_unobserved_in_panel', 'rare_absence', 'lesion_upstream_of_rescued_start']
TYPE_ORDER = ['frameshift', 'stop_gained', 'splice_site', 'start_lost', 'exon_deletion', 'insertion_ge50']
# C-9 (James, review C): the ONE switch point for the lesion-table panel cell rule while James chooses: rule A =
# PL.lesion_cell (C-3: 0 only when REF at every supported member assay); rule B = PL.pool (B-results-60). The gene table is
# B-results-60 either way (b13_recollapse.gene_level_cells).
LESION_RULE = PL.lesion_cell
COLORS = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4', '#6250d6']   # dataviz reference categorical slots 1-5, 7

def setv(s):
    return [x for x in str(s).split(',') if x]

def flag_set(v):
    return v not in ('', '0', 'nan', 'None')

def run_path(res, run):
    if run:
        return Path(run)
    m = re.search(r'run copy `([^`]+)`', open(res / 'README.md').read())
    if not m:
        raise SystemExit('run copy not named in README.md; pass --run')
    return Path(m.group(1))

def run_events(run):
    """Every event of the run (calls/events.*.jsonl.gz): exact carriers / noncarriers / uncertain / unverified lists (events.tsv
    holds only their counts) and the fields that define a lesion's site (b_lesions)."""
    out = {}
    files = sorted(glob.glob(str(run / 'calls' / 'events.*.jsonl.gz')))
    if not files:
        raise SystemExit(f'no calls/events shards in {run}')
    keep = ('event_id', 'unit', 'b_class', 'exon', 'splice_hits', 'pos0', 'ref', 'alt', 'carriers', 'noncarriers', 'uncertain', 'unverified_assemblies')
    for p in files:
        for l in gzip.open(p, 'rt'):
            e = json.loads(l)
            x = {k: e.get(k) for k in keep}; x['noncarriers'] = set(x['noncarriers']); x['unverified_assemblies'] = x['unverified_assemblies'] or []
            out[e['event_id']] = x
    return out

def kde(x, grid, bw):
    # Gaussian kernel reflected at 0 and 100 (positions are bounded); integrates to 1 over [0, 100]
    d = np.zeros_like(grid)
    for c in (x, -x, 200 - x):
        d += np.exp(-0.5 * ((grid[:, None] - c[None, :]) / bw) ** 2).sum(axis=1)
    return d / (len(x) * bw * np.sqrt(2 * np.pi))

def densities(ev):
    pct = pd.to_numeric(ev['position_pct'], errors='coerce')
    grid = np.linspace(0, 100, 401); data = {'position_pct': grid}; xs = {}
    for t in TYPE_ORDER:
        x = pct[(ev['lesion_type'] == t) & pct.notna()].to_numpy(float); xs[t] = x
        if len(x):
            bw = max(2.0, 1.06 * x.std() * len(x) ** -0.2)   # Silverman, floored at 2 percentile points
            data[f'density_{t}'] = kde(x, grid, bw)
    return xs, data

def figure(xs, data, ymax, out, stem, title, n_abs):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    grid = data['position_pct']
    fig, axes = plt.subplots(2, 3, figsize=(10, 5.6), sharex=True)
    for ax, t, col in zip(axes.flat, TYPE_ORDER, COLORS):
        x = xs[t]
        if len(x):
            y = data[f'density_{t}']
            ax.fill_between(grid, y, color=col, alpha=0.25, lw=0); ax.plot(grid, y, color=col, lw=2)
            if len(x) <= 1000:
                ax.plot(x, np.full(len(x), -0.03 * ymax[t]), '|', color=col, ms=4, alpha=0.3)
        ax.set_title(f'{t}  (n = {len(x):,})', fontsize=10, color='#0b0b0b')
        ax.axvspan(0, 5, color='#d9d8d4', alpha=0.5, lw=0); ax.axvspan(95, 100, color='#d9d8d4', alpha=0.5, lw=0)
        ax.set_xlim(0, 100); ax.set_ylim(-0.06 * ymax[t], 1.05 * ymax[t])
        ax.spines[['top', 'right']].set_visible(False); ax.tick_params(labelsize=8, colors='#52514e')
    for ax in axes[1]:
        ax.set_xlabel('lesion position (% of template protein length)', fontsize=9, color='#52514e')
    for ax in axes[:, 0]:
        ax.set_ylabel('density', fontsize=9, color='#52514e')
    fig.suptitle(f'{title}: {sum(len(x) for x in xs.values()):,} lesions\ngene_absent excluded (n = {n_abs:,} cited by LoF rows); shaded = first / last 5%', fontsize=10)
    fig.tight_layout()
    for ext in ('png', 'pdf'):
        fig.savefig(out / f'{stem}.{ext}', dpi=200)
    plt.close(fig)
    pd.DataFrame(data).round(6).to_csv(out / f'{stem}.tsv', sep='\t', index=False)
    return {t: len(x) for t, x in xs.items()}

def main(res, run=None):
    res = Path(res).resolve(); out = res / 'products'; out.mkdir(exist_ok=True)
    checks = []
    def chk(key, value, note=''):
        checks.append(dict(check=key, value=value, note=note)); print(key, value, note, flush=True)
    # ---- inputs
    ev = pd.read_csv(res / 'events.tsv.gz', sep='\t', dtype=str, keep_default_na=False)
    ap = pd.read_csv(res / 'assay_panel.tsv', sep='\t', dtype=str, keep_default_na=False, usecols=['assay_id', 'unit', 'supported', 'member_event_ids'])
    ab = pd.read_csv(res / 'absence_panel.tsv', sep='\t', dtype=str, keep_default_na=False, usecols=['assay_id', 'unit', 'supported', 'member_event_ids'])
    assays = pd.concat([ap.assign(kind='lesion'), ab.assign(kind='absence')])
    # C-2: an event's supported assays = its own and those of the error-prone-only clusters containing it (member_event_ids)
    sup_by_ev = BL.supported_assays_by_event((aid, json.loads(mem), s == '1') for aid, mem, s in zip(assays.assay_id, assays.member_event_ids, assays.supported))
    rows_ix = {a: i for i, a in enumerate(json.load(open(res / 'assay_rows.json')))}
    calls = np.load(res / 'assay_calls.npy')
    panel = json.load(open(res / 'panel_names.json'))
    mp = pd.read_csv(res / 'assembly_panel_mapping.tsv', sep='\t', dtype=str, keep_default_na=False)
    cols = ['unit', 'assembly', 'status', 'event_ids', 'report_class', 'template_basis', 'taxon_group']
    hdr = pd.read_csv(res / 'assembly_calls.tsv.gz', sep='\t', nrows=0).columns
    fl = [f for f in LOF_ROW_FLAGS + ['homopolymer_indel_panel_supported', 'error_prone_indel_panel_supported'] if f in hdr]
    chk('row_flag_columns_missing_in_results', ','.join(f for f in LOF_ROW_FLAGS if f not in hdr) or 'none', 'missing flags are left empty')
    ac = pd.concat([pd.read_csv(res / f, sep='\t', dtype=str, keep_default_na=False, usecols=cols + fl)
                    for f in ('assembly_calls.tsv.gz', 'shared_model_flagged_calls.tsv.gz')])
    tb = ac.drop_duplicates('unit').set_index('unit')['template_basis']
    taxon = ac.drop_duplicates('assembly').set_index('assembly')['taxon_group']
    tlen = pd.read_csv(res / 'unit_coordinates.tsv', sep='\t', dtype=str).set_index('unit')['template_len']
    # ---- lesions (B-results-94, James 2026-10-27): a lesion is a site (unit, b_class, site), not an exact sequence
    rp = run_path(res, run)
    revs = run_events(rp)
    chk('run_copy_used_for_lesions_and_noncarrier_lists', str(rp))
    ev2l, lesd = BL.group(revs.values())
    ev['lesion_id'] = ev.event_id.map(ev2l)
    chk('events_without_lesion(expect 0)', int(ev.lesion_id.isna().sum()))
    mism = [r.event_id for r in ev.itertuples() if set(revs[r.event_id]['carriers']) != set(setv(r.carriers)) or len(revs[r.event_id]['noncarriers']) != int(r.n_noncarriers)
            or len(revs[r.event_id]['uncertain']) != int(r.n_uncertain) or sorted(revs[r.event_id].get('unverified_assemblies', [])) != setv(r.unverified_assemblies)]
    chk('events_where_run_sets_disagree_with_events_tsv(expect 0)', len(mism))
    ev['cited'] = ev.n_LoF_rows_citing.astype(int) > 0
    abs_sup = set(ab.assay_id[ab.supported == '1'])
    sup_by_les = collections.defaultdict(list)
    for e, l in zip(ev.event_id, ev.lesion_id):
        for a in sup_by_ev.get(e, []):
            if a not in sup_by_les[l]:
                sup_by_les[l].append(a)
    lg = ev.groupby('lesion_id')
    lcited = lg.cited.any(); llof = lg.lof_class.first() == '1'; lsup = lg.panel_supported.apply(lambda x: (x == '1').any())
    lab = pd.Series({l: bool(abs_sup & set(a)) for l, a in sup_by_les.items()}).reindex(lcited.index, fill_value=False)
    lbc = lg.b_class.first()
    les_ids = lcited.index[(llof & lcited & lsup).to_numpy()]
    abs_ids = lcited.index[((lbc == 'gene_absent') & lcited & lab).to_numpy()]
    ob_ids = lcited.index[(llof & lcited).to_numpy()]
    chk('lesions_lof_class_cited_panel_supported', len(les_ids), f'{ev[ev.lesion_id.isin(set(les_ids))].unit.nunique()} units; from {int(((ev.lof_class == "1") & ev.cited & (ev.panel_supported == "1")).sum())} such events; {len(ob_ids)} lof_class cited lesions with or without assay')
    chk('lesions_gene_absent_cited_absence_supported', len(abs_ids))
    prone = set(pd.read_csv(res / 'supp_error_prone_assemblies.tsv', sep='\t', dtype=str).query("error_prone == '1'").assembly)
    # citing LoF rows per lesion (distinct rows)
    lof = ac[ac.status == 'LoF'].copy()
    lof['rid'] = np.arange(len(lof))
    lof['eid'] = lof.event_ids.str.split(',')
    lof = lof.explode('eid'); lof['lid'] = lof.eid.map(ev2l)
    sel_ids = list(les_ids) + list(abs_ids)
    lof = lof[lof.lid.isin(set(sel_ids))]
    agg = {}
    for lid, g in lof.groupby('lid'):
        mem = set(lesd[lid]['member_event_ids']); g1 = g.drop_duplicates('rid')
        d = {f'rows_{f}': (int(g1[f].map(flag_set).sum()) if f in g1 else '') for f in LOF_ROW_FLAGS}
        d['rows_reported_separately'] = int(g1.report_class.map(flag_set).sum()); d['n_LoF_rows_citing'] = len(g1)
        d['hp_panel_supported_this_lesion'] = int(any(mem & set(setv(x)) for x in g1.get('homopolymer_indel_panel_supported', [])))
        d['ep_panel_supported_this_lesion'] = int(any(mem & set(setv(x)) for x in g1.get('error_prone_indel_panel_supported', [])))
        agg[lid] = d
    evi = ev.set_index('event_id')
    srows = []
    for lid in sel_ids:
        L_ = lesd[lid]; mem = evi.loc[L_['member_event_ids']]
        rep = mem.assign(nc=mem.n_carriers.astype(int)).sort_values(['nc'], ascending=False, kind='stable').iloc[0]
        car = set(L_['carriers']); fl_ = [setv(x) for x in mem['flags']]
        q = int(mem.q_aa.astype(int).min()); tl = float(tlen[L_['unit']])
        srows.append(dict(lesion_id=lid, member_event_ids=','.join(L_['member_event_ids']), n_members=L_['n_members'], site=L_['site'],
                          gene=rep.gene, unit=L_['unit'], call_scope=rep.call_scope,
                          b_class=L_['b_class'], q_aa=q, frac_protein_after=round(max(0.0, 1 - q / tl), 4), chr=rep.chr, pos0=L_['pos0_min'], pos0_max=L_['pos0_max'],
                          donor=rep.donor, donor_strand=rep.donor_strand, ref=rep.ref, alt=rep.alt, ref_nt=rep.ref_nt, alt_nt=rep.alt_nt,
                          molecular_operation=rep.molecular_operation, homopolymer_status=rep.homopolymer_status, hp_long=rep.hp_long,
                          flags=','.join(sorted(set().union(*map(set, fl_)))), n_carriers=len(car), n_carriers_nonprone=len(car - prone), carriers=','.join(sorted(car)),
                          carriers_called_LoF=','.join(sorted(set().union(*[set(setv(x)) for x in mem.carriers_called_LoF]))),
                          error_prone_only_indel=int(all('error_prone_only_indel' in f for f in fl_)),
                          homopolymer_indel=int(any('homopolymer_indel_not_scored' in f for f in fl_)),
                          unverified=set().union(*[set(revs[e].get('unverified_assemblies', [])) for e in L_['member_event_ids']]) - car))
    sel = pd.DataFrame(srows)
    one = sel.n_members == 1
    chk('single_member_lesions_nonprone_count_vs_events_tsv_mismatch(expect 0)',
        int((sel[one].n_carriers_nonprone.astype(str).to_numpy() != evi.loc[sel[one].member_event_ids, 'n_carriers_nonprone'].to_numpy()).sum()))
    # ---- columns (item 2)
    matched = dict(zip(mp.panel_name[mp.status == 'matched'], mp.assembly[mp.status == 'matched']))
    mis = list(mp.assembly[mp.status == 'mismatched_genotype']); notin = list(mp.assembly[mp.status == 'not_in_panel'])
    assert all(m in panel for m in mis) and all(m in panel for m in matched)
    lines = []; lrows = []
    plat = pd.read_csv(res / 'absence_line_calls.tsv', sep='\t', dtype=str).set_index('line')['platform']
    ep = pd.read_csv(res / 'supp_error_prone_assemblies.tsv', sep='\t', dtype=str).set_index('assembly')
    def lrow(col, src, asm, pn):
        lrows.append(dict(column=col, source=src, assembly=asm, panel_name=pn, taxon_group=taxon.get(asm, '') if asm else '',
                          panel_platform=plat.get(pn, '') if pn else '', assembly_platform=ep.sequencing_platform.get(asm, '') if asm else '',
                          assembly_error_prone=ep.error_prone.get(asm, '') if asm else ''))
        lines.append(col)
    for p in panel:
        if p in mis: lrow(p + '_reseq', 'mismatched_reseq', '', p)
        elif p in matched: lrow(p, 'merged', matched[p], p)
        else: lrow(p, 'panel_only', '', p)
    for a in mis: lrow(a + '_assembly', 'mismatched_assembly', a, '')
    for a in notin: lrow(a, 'assembly_only', a, '')
    L = pd.DataFrame(lrows); L.to_csv(out / 'lines.tsv', sep='\t', index=False)
    chk('line_columns(expect 962)', len(lines), json.dumps(L.source.value_counts().to_dict()))
    # ---- cells (item 3), per lesion
    pidx = {p: i for i, p in enumerate(panel)}
    asm_all = list(mp.assembly)
    n = len(sel); M = np.full((n, len(lines)), -1, np.int8)
    P = np.full((n, len(panel)), -1, np.int8); A = np.full((n, len(asm_all)), -1, np.int8)
    n_unv = 0
    for i, lid in enumerate(sel.lesion_id):
        sub = calls[[rows_ix[a] for a in sup_by_les[lid]]]
        P[i] = LESION_RULE(sub, len(panel))   # C-3 / C-9: lesion rule (switch point LESION_RULE above)
        mem = [revs[e] for e in lesd[lid]['member_event_ids']]; car = set(lesd[lid]['carriers'])
        for j, a in enumerate(asm_all):
            if a in car:
                A[i, j] = 1
            elif all(a in e['noncarriers'] and a not in e.get('unverified_assemblies', []) for e in mem):
                A[i, j] = 0   # noncarrier of every member event
            else:
                n_unv += any(a in e['noncarriers'] and a in e.get('unverified_assemblies', []) for e in mem)
    aidx = {a: j for j, a in enumerate(asm_all)}
    chk('assembly_cells_NA_with_an_unverified_noncarrier_member', n_unv)
    for k, r in L.iterrows():
        if r.source in ('panel_only', 'mismatched_reseq'): M[:, k] = P[:, pidx[r.panel_name]]
        elif r.source in ('assembly_only', 'mismatched_assembly'): M[:, k] = A[:, aidx[r.assembly]]
        else:
            pv = P[:, pidx[r.panel_name]]; av = A[:, aidx[r.assembly]]
            M[:, k] = np.where(pv >= 0, pv, av)   # panel wins whenever callable; the assembly fills only NA
    # ---- concordance on the matched 62 (item 3)
    single = (sel.n_carriers.astype(int) == 1).to_numpy(); ltype = sel.b_class.to_numpy()
    carr_unit = collections.defaultdict(set)   # assemblies carrying any other LoF-class lesion of the unit
    for l_, x in lesd.items():
        if x['b_class'] in TYPE_ORDER + ['gene_absent']:
            for a in x['carriers']:
                carr_unit[(x['unit'], a)].add(l_)
    conc = collections.Counter(); dis = []
    for k, r in L[L.source == 'merged'].iterrows():
        pv = P[:, pidx[r.panel_name]]; av = A[:, aidx[r.assembly]]
        for i in np.flatnonzero((pv >= 0) | (av >= 0)):
            key = ('both' if pv[i] >= 0 and av[i] >= 0 else 'panel_only_callable' if pv[i] >= 0 else 'assembly_fill')
            for grp in ((ltype[i], 'single' if single[i] else 'multi'), ('all', 'single' if single[i] else 'multi'), (ltype[i], 'all'), ('all', 'all')):
                conc[grp + (key, f'asm{av[i] if av[i] >= 0 else "NA"}_panel{pv[i] if pv[i] >= 0 else "NA"}')] += 1
            if pv[i] >= 0 and av[i] >= 0 and pv[i] != av[i]:
                other = carr_unit[(sel.unit.iloc[i], r.assembly)] - {sel.lesion_id.iloc[i]}
                dis.append(dict(lesion_id=sel.lesion_id.iloc[i], unit=sel.unit.iloc[i], lesion_type=ltype[i], n_carriers=sel.n_carriers.iloc[i], line=r.panel_name,
                                assembly_call=int(av[i]), panel_call=int(pv[i]), final=int(pv[i]), assembly_carries_other_LoF_lesion_in_unit=int(bool(other))))
    ct = []
    for (t, s) in sorted({k[:2] for k in conc}):
        g = {k[3]: v for k, v in conc.items() if k[:2] == (t, s)}
        a11, a00, a10, a01 = g.get('asm1_panel1', 0), g.get('asm0_panel0', 0), g.get('asm1_panel0', 0), g.get('asm0_panel1', 0)
        both = a11 + a00 + a10 + a01
        ct.append(dict(lesion_type=t, assembly_class=s, n_both_callable=both, asm1_panel1=a11, asm0_panel0=a00, asm1_panel0=a10, asm0_panel1=a01,
                       agreement=round((a11 + a00) / both, 4) if both else '',
                       asm1_confirmed_rate=round(a11 / (a11 + a10), 4) if a11 + a10 else '',
                       panel_NA_filled_by_asm1=g.get('asm1_panelNA', 0), panel_NA_filled_by_asm0=g.get('asm0_panelNA', 0),
                       panel_callable_asm_NA=g.get('asmNA_panel1', 0) + g.get('asmNA_panel0', 0)))
    pd.DataFrame(ct).to_csv(out / 'matched_concordance.tsv', sep='\t', index=False)
    D = pd.DataFrame(dis, columns=['lesion_id', 'unit', 'lesion_type', 'n_carriers', 'line', 'assembly_call', 'panel_call', 'final', 'assembly_carries_other_LoF_lesion_in_unit'])
    D.to_csv(out / 'matched_disagreements.tsv.gz', sep='\t', index=False)
    d01 = D[D.assembly_call == 0]
    chk('asm0_panel1_cells_assembly_carries_other_LoF_lesion_in_unit', int(d01.assembly_carries_other_LoF_lesion_in_unit.sum()), f'of {len(d01)}; by type ' +
        json.dumps({t: f'{int(x.assembly_carries_other_LoF_lesion_in_unit.sum())}/{len(x)}' for t, x in d01.groupby('lesion_type')}))
    # ---- lesion table metadata (item 4)
    pct = 100 * sel.q_aa.astype(float) / sel.unit.map(tlen).astype(float)
    pct[sel.b_class == 'gene_absent'] = np.nan
    efl = sel['flags'].map(setv)
    meta = pd.DataFrame(dict(
        lesion_id=sel.lesion_id, member_event_ids=sel.member_event_ids, n_members=sel.n_members, site=sel.site,
        gene=sel.gene, unit=sel.unit, call_scope=sel.call_scope, template_basis=sel.unit.map(tb).fillna(''), lesion_type=sel.b_class,
        q_aa=sel.q_aa.where(sel.b_class != 'gene_absent', ''), template_len_aa=sel.unit.map(tlen),
        position_pct=pct.round(3).map(lambda x: '' if np.isnan(x) else x),
        terminal_5pct=pct.map(lambda x: '' if np.isnan(x) else int(x < 5 or x > 95)),
        frac_protein_after=sel.frac_protein_after.where(sel.b_class != 'gene_absent', ''), chr=sel.chr, pos0=sel.pos0, pos0_max=sel.pos0_max,
        donor=sel.donor, donor_strand=sel.donor_strand, ref=sel.ref, alt=sel.alt,
        ref_nt=sel.ref_nt, alt_nt=sel.alt_nt, molecular_operation=sel.molecular_operation, homopolymer_status=sel.homopolymer_status, hp_long=sel.hp_long,
        error_prone_origin_only=(sel.n_carriers_nonprone == 0).astype(int), error_prone_only_indel=sel.error_prone_only_indel,
        homopolymer_indel=sel.homopolymer_indel, majority_event=(sel.n_carriers > len(asm_all) / 2).astype(int),
        event_flags=sel['flags'], n_carriers=sel.n_carriers, n_carriers_nonprone=sel.n_carriers_nonprone, single_assembly=(sel.n_carriers == 1).astype(int),
        carriers=sel.carriers, carriers_called_LoF=sel.carriers_called_LoF,
        carriers_not_LoF=sel.carriers.map(lambda x: len(setv(x))) - sel.carriers_called_LoF.map(lambda x: len(setv(x))),
        n_asm_noncarriers=(A == 0).sum(axis=1), n_asm_uncertain=(A < 0).sum(axis=1), n_asm_unverified=sel.unverified.map(len),
        supported_assays=sel.lesion_id.map(lambda x: ','.join(sup_by_les[x])),
        n_supported_assays=sel.lesion_id.map(lambda x: len(sup_by_les[x])),
        n_panel_ALT=(P == 1).sum(axis=1), n_panel_REF=(P == 0).sum(axis=1), n_panel_NA=(P < 0).sum(axis=1),
        n_1=(M == 1).sum(axis=1), n_0=(M == 0).sum(axis=1), n_NA=(M < 0).sum(axis=1)))
    for c in RC.META:
        if c not in meta:
            meta[c] = sel.lesion_id.map(lambda x: agg.get(x, {}).get(c, '')).values
    meta = meta[RC.META].reset_index(drop=True)
    cells = pd.DataFrame(np.where(M == 1, '1', np.where(M == 0, '0', 'NA')), columns=lines)
    lesion = pd.concat([meta, cells], axis=1)
    order = np.lexsort((lesion.lesion_id.values, lesion.unit.values))
    lesion = lesion.iloc[order].reset_index(drop=True); M = M[order]; P = P[order]
    lesion.to_csv(out / 'lof_lesion_table.tsv.gz', sep='\t', index=False)
    meta = lesion[RC.META]
    chk('lesion_rows', len(lesion), f'{lesion.unit.nunique()} units; ' + json.dumps(lesion.call_scope.value_counts().to_dict()))
    chk('lesion_rows_all_NA(expect 0)', int((M >= 0).sum(axis=1).__eq__(0).sum()))
    for t, c in lesion.lesion_type.value_counts().items():
        chk(f'lesion_rows:{t}', int(c), f'{lesion.unit[lesion.lesion_type == t].nunique()} units')
    cnl = meta.carriers_not_LoF.astype(int)
    chk('carriers_not_LoF_total', int(cnl.sum()), f'{int((cnl > 0).sum())} lesion rows with >= 1; carrier cells total {int(meta.n_carriers.astype(int).sum())}')
    chk('lesion_cells', json.dumps({'1': int((M == 1).sum()), '0': int((M == 0).sum()), 'NA': int((M < 0).sum())}))
    # ---- gene table (item 5)
    # C-9: gene level unchanged (B-results-60): collapse each lesion's pooled cells, not the lesion-table cells
    MG, PG = RC.gene_level_cells(res, meta, lines, M)
    g, gm = RC.collapse(meta, lines, MG)
    RC.write(g, lines, gm, out / 'lof_gene_table.tsv.gz')
    chk('gene_rows', len(g), json.dumps(g.call_scope.value_counts().to_dict()))
    chk('gene_cells', json.dumps({'1': int((gm == 1).sum()), '0': int((gm == 0).sum()), 'NA': int((gm < 0).sum())}))
    # ---- 5% sensitivity (item 6)
    sens = []
    for scope in (None, 'lof_calls'):
        keep0 = RC.select(meta, scopes=[scope] if scope else None)
        keep1 = RC.select(meta, drop_terminal_5pct=True, scopes=[scope] if scope else None)
        g0, m0 = RC.collapse(meta, lines, MG, keep0); g1, m1 = RC.collapse(meta, lines, MG, keep1)
        mm = pd.Series(range(len(g1)), index=g1.unit)
        lost1 = 0; to0 = 0; toNA = 0
        for i, u in enumerate(g0.unit):
            new = m1[mm[u]] if u in mm.index else np.full(len(lines), -1, np.int8)
            lost1 += int(((m0[i] == 1) & (new != 1)).sum()); to0 += int(((m0[i] == 1) & (new == 0)).sum()); toNA += int(((m0[i] == 1) & (new < 0)).sum())
        sens.append(dict(scope=scope or 'all', rows=int(keep0.sum()), rows_dropped=int(keep0.sum() - keep1.sum()),
                         rows_dropped_first5=int((keep0 & (pd.to_numeric(meta.position_pct, errors='coerce') < 5).to_numpy()).sum()),
                         rows_dropped_last5=int((keep0 & (pd.to_numeric(meta.position_pct, errors='coerce') > 95).to_numpy()).sum()),
                         lesion_1_cells_dropped=int((M[keep0 & ~keep1] == 1).sum()), units=len(g0), units_lost=len(g0) - len(g1),
                         gene_1_cells=int((m0 == 1).sum()), gene_1_cells_lost=lost1, gene_1_to_0=to0, gene_1_to_NA=toNA))
    pd.DataFrame(sens).to_csv(out / 'terminal_5pct_sensitivity.tsv', sep='\t', index=False)
    for s in sens:
        chk(f'terminal_5pct:{s["scope"]}', json.dumps({k: v for k, v in s.items() if k != 'scope'}))
    # ---- comparison with panel_gene_matrix_v4 (lof_calls; item 9)
    old = pd.read_csv(res / 'panel_gene_matrix_v4.tsv.gz', sep='\t', dtype=str, keep_default_na=False).set_index('unit')
    lc = (meta.call_scope == 'lof_calls').to_numpy()
    gp, pm = RC.collapse(meta[lc], panel, PG[lc])   # panel calls only (B-results-60 pooled, C-9), before any assembly fill
    comp = collections.Counter(); sanity = 0
    supu = collections.defaultdict(set)
    for aid, u, s in zip(assays.assay_id, assays.unit, assays.supported):
        if s == '1': supu[u].add(aid)
    used = collections.defaultdict(set)
    for u, l_ in zip(meta.unit, meta.lesion_id):
        used[u].update(sup_by_les[l_])
    evc = ev.set_index('event_id')
    def excl_reason(aid):
        mem = json.loads(assays.member_event_ids[assays.assay_id == aid].iloc[0])
        r = set()
        for m_ in mem:
            if m_ not in evc.index: r.add('member_not_in_events'); continue
            x = evc.loc[m_]
            r.add('not_lof_class:' + x.b_class if x.lof_class != '1' and x.b_class != 'gene_absent' else 'not_cited_by_LoF_row' if not x.cited else 'other')
        return '+'.join(sorted(r))
    exr = collections.Counter()
    for u in old.index[~old.index.isin(gp.unit)]:
        for a in supu[u]: exr['unit_absent_from_products:' + excl_reason(a)] += 1
    pmi = {u: i for i, u in enumerate(gp.unit)}
    src = dict(zip(L.panel_name, L.source)); ponly = np.array([src[p] == 'panel_only' for p in panel])
    for u in old.index:
        o = old.loc[u, panel].replace({'NA': '-1'}).astype(int).to_numpy()
        allsup = sorted(supu[u])
        full = calls[[rows_ix[a] for a in allsup]] if allsup else np.empty((0, len(panel)), np.int8)
        rec = np.where((full == 1).any(axis=0), 1, np.where((full == 0).any(axis=0), 0, -1)) if len(full) else np.full(len(panel), -1)
        sanity += int((rec != o).sum())
        new = pm[pmi[u]] if u in pmi else np.full(len(panel), -1, np.int8)
        ex = supu[u] - used[u]
        cause = 'unit_not_in_products' if u not in pmi else ('assays_excluded' if ex else 'same_assays')
        if u in pmi:
            for a in ex: exr['excluded_assay:' + excl_reason(a)] += 1
        for col_set, nm in ((ponly, 'panel_only_columns'), (np.ones(len(panel), bool), 'all_916_panel_columns(pre-fill)')):
            for ov, nv in zip(o[col_set], new[col_set]):
                comp[(nm, cause, 'same' if ov == nv else f'old{ov if ov >= 0 else "NA"}_new{nv if nv >= 0 else "NA"}')] += 1
    cmp_rows = [dict(columns=k[0], unit_cause=k[1], cell=k[2], n_cells=v) for k, v in sorted(comp.items())]
    cmp_rows += [dict(columns='excluded_supported_assays', unit_cause=k, cell='', n_cells=v) for k, v in sorted(exr.items())]
    cmp_rows += [dict(columns='units', unit_cause=k, cell='', n_cells=v) for k, v in (('in_old_matrix', len(old)), ('in_products_lof_calls', len(gp)),
                 ('old_only', int((~old.index.isin(gp.unit)).sum())), ('products_only', int((~gp.unit.isin(old.index)).sum())))]
    pd.DataFrame(cmp_rows).to_csv(out / 'compare_panel_gene_matrix_v4.tsv', sep='\t', index=False)
    chk('old_matrix_recomputed_from_assay_calls_mismatch_cells(expect 0)', sanity)
    for r in cmp_rows:
        if r['columns'] in ('panel_only_columns', 'units', 'excluded_supported_assays'):
            chk(f"compare:{r['columns']}:{r['unit_cause']}:{r['cell']}", r['n_cells'])
    # ---- figures (item 7; coordinator addition: two versions)
    ob = ev[ev.lesion_id.isin(set(ob_ids))].assign(q=lambda d: d.q_aa.astype(int)).groupby('lesion_id').agg(unit=('unit', 'first'), lesion_type=('b_class', 'first'), q=('q', 'min'))
    allev = ob.assign(position_pct=100 * ob.q / ob.unit.map(tlen).astype(float))
    na_b = int(((lbc == 'gene_absent') & lcited).sum())   # gene_absent is not lof_class; counted as cited lesions
    figs = [(densities(meta), 'lesion_position_kde_panel_supported', 'Panel-supported lesions (lesion table)', int((meta.lesion_type == 'gene_absent').sum())),
            (densities(allev), 'lesion_position_kde_all_events', 'All obvious-LoF lesions (lof_class, cited by an LoF row)', na_b)]
    ymax = {t: max([f[0][1][f'density_{t}'].max() for f in figs if f'density_{t}' in f[0][1]] + [1e-9]) for t in TYPE_ORDER}   # same y axis in both
    for (xs, data), stem, title, na in figs:
        ns = figure(xs, data, ymax, out, stem, title, na)
        chk(f'figure:{stem}', json.dumps(ns), f'gene_absent excluded {na}')
    chk('lesions_obvious_lof_all', len(ob_ids), f'lof_class, cited by an LoF row (figure b); from {int(((ev.lof_class == "1") & ev.cited).sum())} events')
    pd.DataFrame(checks).to_csv(out / 'checks.tsv', sep='\t', index=False)
    readme(out, checks)

README = """# Final LoF product tables (B-results-93 / 94, James Schnable 2026-10-27)

Written by `scripts/b13_products.py` from `{res}` (post-processing only; nothing upstream is changed). Rerun the script after
a new results directory is finalized. Check values for this run: `checks.tsv` (copied at the end of this file).

## Lesions (B-results-94, James 2026-10-27): a lesion is a site, not an exact sequence
Events (exact sequence edits) of the same unit, the same b_class and the same site are ONE lesion, whatever the inserted
sequence or length (no sequence or length test; a later deletion inside an inserted TE is not an independent allele).
Site (scripts/b_lesions.py): exon_deletion = the deleted template exon; splice_site = the intron(s) hit (template aa
positions of the event's splice hits; donor and acceptor of one intron share it); gene_absent = the unit; every other class
= pos0. lesion_id = '<unit>:L' + sha1(b_class|site)[:20] (stable).

## Rows of the lesion table (`lof_lesion_table.tsv.gz`)
One row per lesion whose class is an LoF class (lof_class), with >= 1 member event cited by an LoF row and >= 1 member event
in a supported lesion assay (assay_panel.tsv), plus every gene_absent lesion with a cited member whose absence assay
(absence_panel.tsv, existing absence rules, supported == 1) is supported. All call scopes are kept (column call_scope).
Negative-control absence assays are never used. Rows are sorted by unit, then lesion_id.

## Line columns (`lines.tsv`, 962 expected)
The 916 panel lines (panel_names.json order); the 62 assemblies matched to a same-named panel line are merged into that
line's column (source merged); PI544069, PI656031, PI554648, PI533869 (mismatched_genotype, B-results-1) get two columns,
`<name>_reseq` (panel calls) and `<name>_assembly` (assembly calls); then the 42 assemblies not in the panel
(assembly_panel_mapping.tsv status not_in_panel). lines.tsv: column, source (panel_only / merged / mismatched_reseq /
mismatched_assembly / assembly_only), assembly, panel_name, taxon_group (assemblies only, from assembly_calls; no panel
taxon file is in the results), panel_platform (absence_line_calls.tsv), assembly_platform and assembly_error_prone
(supp_error_prone_assemblies.tsv; long-read platform is mostly not_recorded).

## Cell coding (1 = carries the lesion, 0 = reference seen and lesion absent, NA = not callable)
- Panel cells: the supported assays of all member events of the lesion, own assays and the error-prone-only cluster assays
  containing a member (C-2) (assay_calls.npy rows = assay_rows.json, columns = panel_names.json; absence assays: 1 = absent,
  0 = present). Lesion rule (C-3, James): 1 = ALT at any of these assays; 0 = REF at EVERY one; NA otherwise. An assay can
  hold several events; it is used for each lesion they belong to. (Before C: B-results-60 per lesion, 0 = REF at >= 1.)
- Assembly cells: the exact per-event assembly partition of the run (calls/events.*.jsonl.gz of the run copy named in the
  results README; events.tsv.gz holds only its counts). 1 = carrier of any member event (whatever the assembly's allele
  call); 0 = in the noncarriers list of EVERY member event (the assembly's own sequence at the site was anchored and is the reference
  allele, an independently anchored other allele, or a verified competing event) and not in unverified_assemblies;
  NA otherwise (uncertain for a member: absent locus / unmapped or unverified local allele; or a noncarrier listed in that
  member's unverified_assemblies, a rejected instance, B-results-42; set NA to be conservative). The script checks that the run's
  carriers, noncarrier count, uncertain count and unverified list match events.tsv for every row (checks.tsv).
  Why not from the results tables alone: the allele calls (assembly_calls status) do not identify the site-level
  noncarriers (an assembly can be LoF from another lesion yet REF at this site, or intact yet uncertain at this site); on
  r4 the status-based guess disagreed with the exact lists for ~260,000 assembly-event pairs.
- Merged columns (62 matched lines): the panel call wins whenever it is not NA; the assembly call fills only NA panel cells
  (singleton assembly events are contradicted by the matched line far more often than shared ones;
  supp_reseq_confirmation_by_lesion.tsv). matched_concordance.tsv counts every matched cell where both are callable
  (asm1_panel1, asm0_panel0, asm1_panel0, asm0_panel1; agreement; asm1_confirmed_rate = asm1_panel1 / asm1), and the fills
  (panel_NA_filled_by_asm1 / asm0) and panel-callable cells with assembly NA, by lesion_type x assembly_class (single = the
  event has exactly 1 assembly carrier; multi = >= 2; 'all' rows pool). matched_disagreements.tsv.gz lists every disagreeing
  cell (final = the panel call; column assembly_carries_other_LoF_lesion_in_unit = the line's assembly carries another
  LoF-class lesion of the same unit). The mismatched pairs are never compared. Before B-results-94 (exact-sequence events)
  most asm0_panel1 cells were sibling events of one site (same insertion with other breakpoints); grouping events into
  lesions removes those.

## Lesion table leading columns
- lesion_id, member_event_ids, n_members, site (see Lesions).
- gene, unit, call_scope, template_basis (unit's, from assembly_calls / shared_model_flagged_calls).
- Per-lesion values from the member events: q_aa = the smallest member q_aa; pos0 / pos0_max = smallest / largest member
  pos0; ref, alt, ref_nt, alt_nt, molecular_operation, homopolymer_status, hp_long, chr, donor, donor_strand = the member
  with the most carriers (ties: first event_id); event_flags = union of member flags; error_prone_origin_only = no
  non-error-prone carrier in the union (supp_error_prone_assemblies.tsv); error_prone_only_indel = every member flagged;
  homopolymer_indel = any member; majority_event = union carriers > 54.
- lesion_type = events b_class.
- q_aa: 0-based template amino-acid index of the first affected residue, mapped from the donor CDS onto the
  TEMPLATE protein (not the carrier's protein). Empty for gene_absent.
- template_len_aa = template protein length in aa (unit_coordinates.tsv template_len = templates qlen; identical to the
  template_len column of assembly_calls).
- position_pct = 100 * q_aa / template_len_aa (0 = first residue, 100 = past the last; = 100 * (1 - frac_protein_after)).
  Empty for gene_absent.
- terminal_5pct = 1 if position_pct < 5 or > 95 (MacArthur first/last-5% rule); empty for gene_absent.
- frac_protein_after = 1 - q_aa / template_len_aa; ref / alt cut at 200 nt as in events.tsv (full alleles in
  events_alleles.jsonl.gz).
- error_prone_origin_only, error_prone_only_indel, homopolymer_indel (event flag homopolymer_indel_not_scored = a
  homopolymer indel by the b_events.hp_indel rule), majority_event: 0/1 from the event flags; event_flags = all flags.
- n_carriers, n_carriers_nonprone, carriers, carriers_called_LoF: unions over the members; single_assembly = n_carriers == 1;
  carriers_not_LoF = carriers whose allele call at this unit is not LoF (e.g. lesion upstream of a rescued start).
- n_asm_noncarriers / n_asm_uncertain: assemblies coded 0 / NA by the rule above (108 assemblies, before merging);
  n_asm_unverified: union of the members' unverified assemblies that are not carriers.
- n_LoF_rows_citing (distinct LoF rows citing any member); supported_assays, n_supported_assays (assays used for the panel cells).
- n_panel_ALT / n_panel_REF / n_panel_NA: the per-event panel code over the 916 panel lines before any merge.
- n_1 / n_0 / n_NA: the final row over the 962 columns.
- hp_panel_supported_this_lesion / ep_panel_supported_this_lesion: 1 if a citing LoF row lists a member event in
  homopolymer_indel_panel_supported / error_prone_indel_panel_supported (panel rescue).
- rows_<flag>: number of distinct citing LoF rows with that row flag set (downstream_met_keeps_ge70, intact_paralog_in_locus,
  tandem_array_005G1926_1932, insertion_full_length_orf, suspicious_no_event, single_assembly_unobserved_in_panel,
  rare_absence, lesion_upstream_of_rescued_start); rows_reported_separately = citing rows with a report_class. Empty when
  the flag column is not in this results directory (downstream_met_keeps_ge70 exists from r5 on).

## LoF alleles not genotypable in the panel (B-results-95, James 2026-10-27)
Lesions detected in assemblies with no supported panel assay are not rows of the lesion or gene tables; they stay in the
headline assembly-level numbers and are counted once in the results' summary_counts.tsv
(LoF_alleles_detected_from_assemblies_but_not_genotypable_in_panel, by scope and lesion type).

## Gene table (`lof_gene_table.tsv.gz`)
One row per unit (gene = unit without '#primary', as in panel_gene_matrix_v4), B-results-60 (C-9, gene level unchanged):
panel cells = b_panel_lib.pool over the supported assays of the unit's lesion rows (1 = ALT at any; 0 = REF at >= 1 and ALT
at none; NA otherwise), computed from each row's B-results-60 cells (b13_recollapse.gene_level_cells), never from the
lesion-table cells (those follow LESION_RULE); merged columns: the assembly fills only NA, as in the lesion table. Leading columns gene, unit, call_scope, template_basis, n_lesions, lesion_types, n_1, n_0,
n_NA; the same 962 columns.

## Re-collapsing with filters (`scripts/b13_recollapse.py`)
`b13_recollapse.py lof_lesion_table.tsv.gz out.tsv.gz [--drop-types a,b] [--pct-min X] [--pct-max Y] [--drop-terminal-5pct]
[--drop-flags col,...] [--scopes lof_calls,...]` re-derives the gene table from the kept lesion rows; run it on the lesion table inside its results directory (it reads
<results>/assay_calls.npy, assay_rows.json, panel_names.json and products/lines.tsv) (functions
read_lesions / select / gene_level_cells (B-results-60 pool per lesion row) / collapse / write). gene_absent rows (no position) are kept by the position filters.
terminal_5pct_sensitivity.tsv: dropping terminal_5pct rows, all scopes and lof_calls only: rows dropped (first / last 5%),
lesion 1-cells dropped, units lost (no lesion row left), gene 1-cells lost (became 0 or NA).

## Comparison with panel_gene_matrix_v4.tsv.gz (`compare_panel_gene_matrix_v4.tsv`)
lof_calls units only (the old matrix's scope). Our panel-only gene code (panel calls only, before any assembly fill) vs the
old matrix, cell by cell, on the panel_only columns and on all 916 panel columns; units classed same_assays (the lesion rows
use every supported assay of the unit; expected identical, C-9), assays_excluded (some supported assays of the unit are not used
by any lesion row) and unit_not_in_products. excluded_supported_assays: why each unused supported assay is out (its member
events are not lof_class, e.g. stop_lost_by_frameshift, or not cited by an LoF row). The old matrix is first recomputed
from assay_calls.npy as a sanity check (expect 0 mismatching cells).

## Figures
lesion_position_kde_panel_supported.{{png,pdf,tsv}}: lesion-table rows; lesion_position_kde_all_events.{{png,pdf,tsv}}: all
obvious-LoF lesions (LoF class, >= 1 member cited by an LoF row, with or without a panel assay; the file name is kept). Same style and axes (x 0-100; per lesion type the same y range in both figures): one
panel per lesion type (n in each panel title), Gaussian kernel density of position_pct reflected at 0 and 100 (bandwidth =
Silverman's rule, floored at 2 percentile points), tick marks = individual events (types with <= 1,000 events), shaded = first / last 5%. gene_absent
is excluded (count in the title: the gene_absent lesion rows; for the all-events figure the gene_absent lesions cited by an
LoF row, which are not lof_class and so are outside that set anyway). The .tsv files hold the plotted densities (grid of 401 points).

## Checks (this run)
{checks}
"""

def readme(out, checks):
    t = '\n'.join(f"- {c['check']}: {c['value']}" + (f" ({c['note']})" if c['note'] else '') for c in checks)
    open(out / 'README.md', 'w').write(README.format(res=out.parent, checks=t))

if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('results', nargs='?', default=str(Path(__file__).resolve().parent.parent / 'genome/results'))
    p.add_argument('--run', help='local run copy holding calls/events.*.jsonl.gz (default: the one named in results/README.md)')
    a = p.parse_args(); main(a.results, a.run)
