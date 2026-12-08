#!/usr/bin/env python3
"""B panel step (916 lines). Modes: design | counts --index i | designcheck | pack | coverage | absence --index i | panel.
Pipeline C (BUILD_C_BRIEF, C-1): mode pack replaces calibrate / kidx / lookup (removed, C-10): panel presence comes from the r6 recount
(<run>/recount), packed at count >= 1 for absence and coverage and count >= 2 for two-sided assays; then coverage,
absence x100 and panel as before (C-1 .. C-4 below).

Reuses v5.4: assays.build (exact + shared-junction assays), canonical 31-mers across the exact event with
offset groups and ALT/REF exclusivity (kmers.design logic), the native whole-genome counter (count_kmers),
the bounded read-only table lookup with exact-key cross-check (table.lookup), local copy-number handling
(panel.specificity), two-sided calls and support rules (panel.call_groups / panel.support: >=3 groups,
>=2 strict carriers on any platform (B-rev6-5, indels included), carrier concordance >=50%, noncarrier false-ALT
<=10% among >=5, non-error-prone origin with the substitution rescue at >=2 strict carriers on any platform).
Removed (SPEC_B): the v5.4 headline specificity/frequency-consistency/uncertain-enrichment gates and tiers.
Removed (B-rev6-2, James): reverted (ancestral-state) assays; genes with no intact sorghum allele are set aside.
Added (B-rev6-6, James final): one-sided whole-gene absence genotyping (modes coverage and absence; b_absence.py).
Scope (decision B-20, rev 2; B-rev6-6): headline matrix = call_scope lof_calls; association matrix = lof_calls +
shared_model_flagged + association_unconfirmed (btx623_unconfirmed) + the absence assays of missing-in-BTx623 genes.
In both matrices a whole-gene absence is 1.
"""
import argparse
import collections
import gzip
import json
import os
import subprocess
from pathlib import Path
import numpy as np
import config as C
from common import read_tsv, write_tsv, write_json, jsonlines, stable_id, norm_name, require_compute
import lofcore as L
from kmers import canonical, encode
import assays as V5A
import b_panel_lib as P
import b_absence as BAB
import b_stage

def wjson_marker(path, obj):
    """B-rev9-2: a stage's completion marker JSON, written atomically (.part then rename)."""
    b_stage.finish(path, json.dumps(obj, sort_keys=True, indent=2) + '\n')

ASSAY_SCOPES = ('lof_calls', 'shared_model_flagged', 'association_unconfirmed')   # B-rev2: association variant set
ABSENCE_SCOPES = ASSAY_SCOPES + ('missing_assembly_only',)   # B-rev6-6: presence/absence assays also for missing-in-BTx623 genes
ABS_TYPES = ('gene_absent', 'gene_absent_control', 'gene_absent_candidate')   # B-results-98: one-sided whole-gene k-mer assays

def calls_iter(run, kind):
    for p in sorted((run / 'calls').glob(f'{kind}.*.jsonl.gz')):
        yield from jsonlines(p)

# B-results-100 / B-results-104 (James 2026-10-27: "add a test for the class of thing ... completely missed in r5"; review
# B-final B2): per assay category the assays and those with >= 1 ALT k-mer (absence / control: >= 1 gene k-mer at design,
# >= 1 marker after the genome counts) after that stage's filters, written to kmer/design_category_check.json.
# Categories: control, absence, absence_candidate, cluster, error_prone_only, homopolymer, and every other assay by its type
# (b_class; exon_intron_boundary_unresolved and junction_family are types of their own). Assays with an N in a member event's
# edit (member_has_N) are left out of the fractions.
# Historical floors are warnings. Categories covered by the former checks fail below 10%,
# except absence_candidate after genome counts, where an intact copy elsewhere can remove all markers.
GATE_FLOORED = {'error_prone_only', 'cluster', 'absence', 'control'}
CATEGORY_FLOOR = {'design': 0.90, 'after_genome_counts': 0.50}
DESIGN_FLOOR_OTHER = 0.70   # B-results-107 (harness: every such category >= 0.98 at design)
GATE_MIN_UNITS = 10   # a category spread over fewer units is reported only (one odd unit, e.g. a tandem-paralog locus, can lack k-mers)
CLUSTER_BUILT_MIN = 0.90
CATEGORY_ABORT_FLOOR = 0.10

def assay_category(a):
    t = a.get('type'); fl = a.get('flags') or []
    if t == 'gene_absent_control':
        return 'control'
    if t == 'gene_absent':
        return 'absence'
    if t == 'gene_absent_candidate':
        return 'absence_candidate'
    if a.get('resolution') == 'error_prone_cluster':
        return 'cluster'
    if 'error_prone_only_indel' in fl:
        return 'error_prone_only'
    if 'homopolymer_indel_not_scored' in fl:
        return 'homopolymer'
    return t or 'unknown'

def category_check(path, stage, assays, has_alt, clusters=None):
    """B-results-104: write the stage's section of design_category_check.json; SystemExit when the gate fails.
    clusters = (clusters formed, cluster assays built) at the design stage."""
    n = collections.Counter(); k = collections.Counter(); nN = collections.Counter(); nu = collections.defaultdict(set)
    for a in assays:
        c = assay_category(a)
        if a.get('member_has_N'):
            nN[c] += 1; continue
        n[c] += 1; k[c] += bool(has_alt(a)); nu[c].add(a.get('unit') or a['assay_id'])
    fl = CATEGORY_FLOOR[stage]
    cats = {c: dict(assays=n[c], units=len(nu[c]), with_alt_kmers=k[c], fraction=round(k[c] / n[c], 4) if n[c] else None,
                    assays_with_N_excluded=nN[c], gated='report_only') for c in sorted(set(n) | set(nN))}
    failed = []
    warnings = []
    for c in sorted(n):
        if c == 'absence_candidate' and stage == 'after_genome_counts':
            continue
        if c not in GATE_FLOORED and len(nu[c]) < GATE_MIN_UNITS:
            continue
        warning_floor = fl if c in GATE_FLOORED else DESIGN_FLOOR_OTHER if stage == 'design' else None
        cats[c]['gated'] = 'warning_and_catastrophic_floor' if warning_floor is not None else 'catastrophic_floor'
        fraction = k[c] / n[c]
        if fraction < CATEGORY_ABORT_FLOOR:
            failed.append(c)
        elif warning_floor is not None and fraction < warning_floor:
            warnings.append(f'{c}: {fraction:.1%} < {warning_floor:.0%}')
    doc = json.loads(Path(path).read_text()) if Path(path).exists() else {}
    sec = dict(floor=fl, floored=sorted(GATE_FLOORED), min_units_for_empty_check=GATE_MIN_UNITS, categories=cats)
    if clusters is not None:
        formed, built = clusters
        sec['clusters'] = dict(formed=formed, built=built, fraction=round(built / formed, 4) if formed else None, min=CLUSTER_BUILT_MIN)
        if formed and built / formed < CATEGORY_ABORT_FLOOR:
            failed.append('clusters_built')
        elif formed and built / formed < CLUSTER_BUILT_MIN:
            warnings.append(f'clusters_built: {built / formed:.1%} < {CLUSTER_BUILT_MIN:.0%}')
    sec.update(failed=failed, warnings=warnings, abort_below=CATEGORY_ABORT_FLOOR, ok=not failed)
    doc[stage] = sec
    tmp = str(path) + '.part'
    with open(tmp, 'w') as f:
        json.dump(doc, f, indent=2, sort_keys=True)
    os.replace(tmp, path)
    print('design category check', stage, json.dumps({c: f"{x['with_alt_kmers']}/{x['assays']}" for c, x in cats.items()}), sec.get('clusters', ''), flush=True)
    for warning in warnings:
        print(f'WARNING: design category check ({stage}): {warning}', flush=True)
    if failed:
        raise SystemExit(f'design category check ({stage}) FAILED for {failed}: see {path}')

def window_kmers(w):
    rows = []
    for start in range(w['hi'] - C.K + 1, w['lo'] + 1):
        if w['lo'] == w['hi'] and (start >= w['lo'] or start + C.K <= w['lo']):
            continue
        j = start - w['start']; seq = w['seq'][j:j + C.K]
        if j < 0 or len(seq) != C.K or set(seq) - set('ACGT'):
            continue
        rows.append((f"J{w['site']}:{w['lo'] - start}", canonical(seq)))
    return rows

def lesion_assays(byunit, wbyunit, cwin, clusters, ev, asm, prone, scope):
    """Two-sided assays of the event and cluster windows (v5.4 assays.build per unit + B-results-97 cluster assays).
    byunit: unit -> events; wbyunit: unit -> windows (cluster windows excluded); cwin: cluster id -> its synthetic ALT windows;
    clusters: cluster id -> (unit, member ids); scope: unit -> call_scope. Returns (assays, eligible windows)."""
    assays, windows = [], []
    for unit, es in byunit.items():
        a, w = V5A.build(es, wbyunit[unit], asm, sorted(prone))
        syn = {x['event_id'] for x in w if x.get('synthetic') and x['role'] == 'ALT'}
        for x in a:
            x['unit'] = unit; x['call_scope'] = scope[unit]; x['orientation'] = 'lesion_is_ALT'
            x['synthetic_alt'] = int(x['assay_id'] in syn)   # B-results-97: ALT k-mers from the donor with the edit(s) applied
        assays += a; windows += w
    # B-results-97: one assay per error-prone-only cluster: ALT = the whole cluster applied to the donor (synthetic), REF = the
    # members' REF windows of the cluster's noncarriers (assemblies that are noncarriers of every member)
    evmap = {e['event_id']: e for e in ev}
    for cid, (unit, mem) in sorted(clusters.items()):
        es = [evmap[m] for m in mem if m in evmap]
        if len(es) != len(mem) or not cwin[cid]:
            continue
        car = set.intersection(*(set(e['carriers']) for e in es)); non = set.intersection(*(set(e['noncarriers']) for e in es)) - car
        assays.append(dict(assay_id=cid, event_id=cid, gene=unit, unit=unit, call_scope=scope[unit], orientation='lesion_is_ALT',
                           member_event_ids=list(mem), resolution='error_prone_cluster', carriers=sorted(car), noncarriers=sorted(non),
                           uncertain=sorted(set(asm) - car - non), subtype_exclusion_carriers=[], allowed_alt_kmers=None,
                           n_carriers_nonprone=len(car - prone), functional_carrier_exceptions=[], type='error_prone_indel_cluster',
                           functional_category=es[0]['functional_category'], functional_consequence='error_prone_indel_cluster',
                           large_insertion=False, is_indel=True, homopolymer_status='not_applicable', hp_long=None,
                           flags=sorted({'error_prone_indel_cluster'} | {f for e in es for f in e['flags']}), synthetic_alt=1,
                           consequence_ids=sorted({e['consequence_id'] for e in es}), component_ids=sorted({e['component_id'] for e in es})))
        windows += cwin[cid] + [dict(w, event_id=cid, member_source=w['event_id']) for m in mem for w in wbyunit[unit]
                                if w['event_id'] == m and w['role'] == 'REF' and w['assembly'] in non]
    return assays, windows

def design_rows(assays, windows):
    """ALT / REF k-mer groups of every assay (k-mers in both roles and, for shared-junction assays, ALT k-mers outside the
    shared set dropped): the design B saves; the C-side filters (specificity, table presence, near-universal) are not applied."""
    groups = collections.defaultdict(lambda: collections.defaultdict(set))
    for w in windows:
        for g, k in window_kmers(w):
            groups[(w['event_id'], w['role'])][g].add(k)
    amap = {a['assay_id']: a for a in assays}
    rows = []; keys = set()
    for aid, a in amap.items():
        alt = set().union(*groups[(aid, 'ALT')].values()) if groups[(aid, 'ALT')] else set()
        ref = set().union(*groups[(aid, 'REF')].values()) if groups[(aid, 'REF')] else set()
        both = alt & ref
        allowed = set(a['allowed_alt_kmers']) if a.get('allowed_alt_kmers') is not None else None
        for role in ('ALT', 'REF'):
            for g, ks in sorted(groups[(aid, role)].items()):
                for k in sorted(ks):
                    if k in both or (role == 'ALT' and allowed is not None and k not in allowed):
                        continue
                    rows.append(dict(assay_id=aid, role=role, group=g, kmer=k)); keys.add(k)
    return rows, keys

def design(run):
    require_compute()
    out = C.output(run / 'kmer'); out.mkdir(parents=True, exist_ok=True)
    b_stage.guard(out / 'design_summary.json', [out / x for x in ('design.tsv.gz', 'assays.jsonl.gz', 'kmers.txt', 'kmers.npy', 'absence_index.npy',
                                                                   'absence_index_offsets.json', 'control_index.npy')])   # B-rev9-2
    T = {u['unit_id']: u for u in json.load(gzip.open(run / 'templates/templates.json.gz'))['units']}
    asm = C.assemblies()
    prone = set(json.loads(sorted((run / 'calls').glob('done.*'))[0].read_text())['prone'])
    lof_events = collections.defaultdict(set)
    for r in calls_iter(run, 'calls'):
        if r['status'] == 'LoF' and (r['call_scope'] in ASSAY_SCOPES or (r['call_scope'] in ABSENCE_SCOPES and r['lesion_type'] == 'gene_absent')):
            for e in filter(None, r['event_ids'].split(',')):
                lof_events[r['unit']].add(e)
        if r['call_scope'] in ASSAY_SCOPES:
            # B-results-30 (James 2026-10-26; reverses B-results-22): homopolymer indel events behind unscored lesions get
            # assays (panel rescue, b07_report.hp_rescue)
            if r.get('hp_rescue') and json.loads(r['hp_rescue']).get('eligible'):   # B-results-46: eligible rows only
                for e in filter(None, (r.get('homopolymer_indel_event_ids') or '').split(',')):
                    lof_events[r['unit']].add(e)
            if r.get('ep_rescue') and json.loads(r['ep_rescue']).get('eligible'):   # B-results-74: error-prone-only indels
                for e in filter(None, (r.get('error_prone_indel_event_ids') or '').split(',')):
                    lof_events[r['unit']].add(e)
    # B-results-99 (James 2026-10-27, final B run: B is never rerun, so it designs generously): assays for EVERY event of the
    # events table (not only the events behind LoF rows, lof_events, kept for the record in design_summary), every
    # error-prone-only cluster (B-results-97) and every absence / absence-candidate / control unit
    ev = list(calls_iter(run, 'events'))
    n_lof_events = sum(len(v) for v in lof_events.values())
    clusters = {}
    for e in ev:
        if e.get('ep_cluster_id'):
            clusters[e['ep_cluster_id']] = (e['unit'], e['ep_cluster_members'])
    keep = {e['event_id'] for e in ev} | set(clusters)
    # B-rev6-6: one-sided whole-gene absence assays: union of the canonical 31-mers of every distinct intact allele (no thinning),
    # streamed (allele sequences are not kept in memory)
    abs_ev = [e for e in ev if e['type'] in ABS_TYPES]; ev = [e for e in ev if e['type'] not in ABS_TYPES]
    abs_ids = {e['event_id'] for e in abs_ev}; abs_union = {x: np.zeros(0, np.uint64) for x in abs_ids}; win = []
    for w in calls_iter(run, 'windows'):
        if w['event_id'] not in keep:
            continue
        if w['role'] == 'GENE':
            if w['event_id'] in abs_ids:
                c, ok = BAB.kmer_codes(w['seq']); abs_union[w['event_id']] = np.union1d(abs_union[w['event_id']], c[ok])
            continue
        win.append(w)
    byunit = collections.defaultdict(list)
    for e in ev:
        byunit[e['unit']].append(e)
    wbyunit = collections.defaultdict(list)
    eunit = {e['event_id']: e['unit'] for e in ev}
    cwin = collections.defaultdict(list)
    for w in win:
        if w['event_id'] in clusters:
            cwin[w['event_id']].append(w); continue
        wbyunit[eunit[w['event_id']]].append(w)
    assays, windows = lesion_assays(byunit, wbyunit, cwin, clusters, ev, asm, prone, {u: T[u]['call_scope'] for u in T})
    for e in abs_ev:
        assays.append(dict(assay_id=e['event_id'], event_id=e['event_id'], gene=e['unit'], unit=e['unit'], call_scope=T[e['unit']]['call_scope'],
                           member_event_ids=[e['event_id']], resolution='one_sided_gene_kmers', orientation='absence_one_sided', carriers=e['carriers'],
                           noncarriers=e['noncarriers'], uncertain=e['uncertain'], subtype_exclusion_carriers=[], allowed_alt_kmers=None,
                           n_carriers_nonprone=e['n_carriers_nonprone'], type=e['type'], functional_category=e['functional_category'],
                           functional_consequence='gene_absent', large_insertion=False, is_indel=False, homopolymer_status='not_applicable', hp_long=None,
                           flags=e['flags'], consequence_ids=[e['event_id']], component_ids=[e['event_id']], n_intact_alleles=e.get('n_intact_alleles'),
                           n_union_kmers=int(len(abs_union[e['event_id']]))))
    assays.sort(key=lambda a: a['assay_id'])   # B-perf-3: output order independent of sharding
    nset = {e['event_id'] for e in ev if 'N' in (e['ref'] + e['alt']).upper()}
    for a in assays:   # B-results-104: assays with an N (assembly gap) in a member event's edit (left out of the gate fractions)
        a['member_has_N'] = int(any(m in nset for m in a['member_event_ids']))
    rows, keys = design_rows(assays, windows)
    # B-results-100 / 104: design-stage gate (before any design output is written)
    with_alt = {r['assay_id'] for r in rows if r['role'] == 'ALT'}
    category_check(out / 'design_category_check.json', 'design', assays,
                   lambda a: (a.get('n_union_kmers') or 0) > 0 if a['type'] in ABS_TYPES else a['assay_id'] in with_alt,
                   clusters=(len(clusters), sum(a.get('resolution') == 'error_prone_cluster' for a in assays)))
    rows.sort(key=lambda r: (r['assay_id'], r['role'], r['group'], r['kmer']))
    write_tsv(out / 'design.tsv.gz', rows, ['assay_id', 'role', 'group', 'kmer'])
    with gzip.open(out / 'assays.jsonl.gz', 'xt') as f:
        for a in assays:
            f.write(json.dumps(a, separators=(',', ':')) + '\n')
    # key space (B-rev6-6): [two-sided assay k-mers, sorted] + [absence union k-mers, grouped by assay, new ones only]
    # + [coverage control k-mers, new ones only]. Every key once (count_kmers refuses duplicates).
    ka = np.array(sorted(encode(k) for k in keys), dtype=np.uint64)
    abs_index = {}
    allabs = np.unique(np.concatenate(list(abs_union.values()))) if abs_union else np.zeros(0, np.uint64)
    newabs = np.setdiff1d(allabs, ka, assume_unique=True)
    lay = []   # absence keys laid out assay by assay (the first assay that uses a key places it)
    taken = np.zeros(len(newabs), bool)
    for aid in sorted(abs_union):
        u = abs_union[aid]
        j = np.searchsorted(newabs, u); inb = (j < len(newabs)); inb[inb] = newabs[j[inb]] == u[inb]
        jj = j[inb]; fresh = jj[~taken[jj]]; taken[fresh] = True
        lay.append(newabs[fresh])
    absblock = np.concatenate(lay) if lay else np.zeros(0, np.uint64)
    ctrl = np.setdiff1d(BAB.control_candidates(), np.concatenate([ka, absblock]))
    allkeys = np.concatenate([ka, absblock, ctrl]).astype(np.uint64)
    srt = np.argsort(allkeys, kind='stable'); sk = allkeys[srt]
    for aid in sorted(abs_union):
        abs_index[aid] = np.sort(srt[np.searchsorted(sk, abs_union[aid])])
    offs = {}; cat = []; o = 0
    for aid in sorted(abs_index):
        offs[aid] = [o, o + len(abs_index[aid])]; o += len(abs_index[aid]); cat.append(abs_index[aid])
    np.save(out / 'absence_index.npy', np.concatenate(cat).astype(np.int64) if cat else np.zeros(0, np.int64))
    write_json(out / 'absence_index_offsets.json', offs)
    np.save(out / 'control_index.npy', np.arange(len(ka) + len(absblock), len(allkeys), dtype=np.int64))
    with open(out / 'kmers.txt', 'xb') as f:
        for s0 in range(0, len(allkeys), 1 << 22):
            f.write(BAB.decode(allkeys[s0:s0 + (1 << 22)]))
    np.save(out / 'kmers.npy', allkeys)
    wjson_marker(out / 'design_summary.json', dict(assays=len(assays), absence_assays=len(abs_ev), absence_union_kmers=int(len(allabs)),
               absence_new_kmers=int(len(absblock)), control_kmers=int(len(ctrl)), n_assay_keys=int(len(ka)), events=len(ev),
               kmers=int(len(allkeys)), design_rows=len(rows), events_behind_LoF_rows=n_lof_events, error_prone_clusters=len(clusters),
               cluster_assays=sum(a.get('resolution') == 'error_prone_cluster' for a in assays),
               absence_candidate_assays=sum(a['type'] == 'gene_absent_candidate' for a in assays),
               units_absent_type_call_without_intact_allele=sum(int(m.get('absence_markers_unavailable', 0)) for m in calls_iter(run, 'meta'))))   # B-results-103
    print(len(assays), 'assays', len(abs_ev), 'absence', len(allkeys), 'kmers', flush=True)

def design_check(run):
    """B-results-100: after the genome counts, per category the assays with >= 1 ALT k-mer passing specificity (synthetic ALT:
    absent from noncarriers, B-results-97; multicopy / local-copy rules as in panel) and the absence / control assays with
    >= 1 marker (in >= 1 intact assembly, in no absent assembly, single-copy in intact ones; the table filter is C)."""
    require_compute()
    kd = run / 'kmer'; asm = C.assemblies(); aidx = {a: i for i, a in enumerate(asm)}
    b_stage.guard(kd / 'design_check.done')
    nka = json.load(open(kd / 'design_summary.json'))['n_assay_keys']
    allk = np.load(kd / 'kmers.npy', mmap_mode='r'); kidx = {int(k): i for i, k in enumerate(np.asarray(allk[:nka]))}
    cnt = [np.memmap(kd / 'genome_counts' / f'{a}.bin', dtype=np.uint8, mode='r') for a in asm]
    for a, c in zip(asm, cnt):
        if len(c) != len(allk):
            raise ValueError('incomplete genome counts ' + a)
    gc = np.zeros((nka, len(asm)), dtype=np.uint8)
    for j, c in enumerate(cnt):
        gc[:, j] = c[:nka]
    alt = collections.defaultdict(set)
    for r in read_tsv(kd / 'design.tsv.gz'):
        if r['role'] == 'ALT':
            alt[r['assay_id']].add(kidx[encode(r['kmer'])])
    assays = list(jsonlines(kd / 'assays.jsonl.gz'))
    offs = json.load(open(kd / 'absence_index_offsets.json')); cat = np.load(kd / 'absence_index.npy')
    abs_ok = set()
    if len(cat):
        ab = {a['assay_id']: a for a in assays if a['type'] in ABS_TYPES}
        order = sorted(offs); key_assay = np.zeros(len(cat), np.int64)
        car = np.zeros((len(order), len(asm)), bool); non = np.zeros((len(order), len(asm)), bool)
        for i, aid in enumerate(order):
            key_assay[offs[aid][0]:offs[aid][1]] = i
            car[i, [aidx[x] for x in ab[aid]['carriers']]] = True; non[i, [aidx[x] for x in ab[aid]['noncarriers']]] = True
        m1 = np.zeros(len(cat), bool); m2 = np.ones(len(cat), bool); m3 = np.ones(len(cat), bool)
        for j, c in enumerate(cnt):
            v = np.asarray(c[cat]); nj = non[key_assay, j]; cj = car[key_assay, j]
            m1 |= nj & (v >= 1); m2 &= ~(cj & (v > 0)); m3 &= ~(nj & (v > 1))
        ok = m1 & m2 & m3
        for i, aid in enumerate(order):
            if ok[offs[aid][0]:offs[aid][1]].any():
                abs_ok.add(aid)
    def has_alt(a):
        if a['type'] in ABS_TYPES:
            return a['assay_id'] in abs_ok
        idx = sorted(alt.get(a['assay_id'], ()))
        if not idx:
            return False
        ci = [aidx[x] for x in a['carriers']]; ni = [aidx[x] for x in a['noncarriers']]
        return any(P.specificity(gc[i], ci, ni, require_good=not a.get('synthetic_alt')) for i in idx)
    category_check(kd / 'design_category_check.json', 'after_genome_counts', assays, has_alt)
    b_stage.finish(kd / 'design_check.done')

def counts(run, index):
    require_compute()
    asm = C.assemblies()[index - 1]
    o = C.output(run / 'kmer/genome_counts' / f'{asm}.bin'); o.parent.mkdir(parents=True, exist_ok=True)
    tmp = b_stage.atomic(o)
    b_stage.guard(o, [tmp])   # B-rev9-2: count into .part, then rename
    f = L.keyfile().get(asm)
    paths = [f] if f and Path(f).exists() else [f'{C.MCD}/chr{c}/{asm}.fa' for c in C.CHROMS]
    subprocess.run([str(C.ROOT / 'bin/count_kmers'), str(run / 'kmer/kmers.txt'), str(tmp), *paths], check=True)
    os.replace(tmp, o)
    print('counted', asm, flush=True)

# C-10 (James, review C fix 2): calibrate() (v4 table calibration) and the calibrate / lookup modes are removed, so a C run
# directory can never get v4-table presence (B archive: scripts/superseded_B-results/b06_panel.before_C_fix.py; b_lookup.py kept).

PACK_CHUNK = 1 << 21   # C-1: k-mers per packing chunk (memory ~ chunk x 960 bytes of bools)

def pack(run):
    """Pack r6 recount presence into presence_words.npy (count >= 1, all keys for absence and coverage) and
    presence_words_c2.npy (count >= 2, two-sided assay key prefix only). Each row has ceil(n/64) little-endian
    uint64 words, bit j = panel line j. Write
    found.npy all true (every whitelist k-mer was counted in every line; no 'not in table' filter remains). Lines and order:
    manifest.tsv by col; they must equal the v4 column names and order (C.KMER_NAMES) and each platform the v4 column source
    (C.KMER_COLSRC). Fails when a line lacks a .done carrying the whitelist md5 (kmer/kmers.txt.md5) and the manifest row's col and
    sample (C-12), or a .bin is not n_kmers
    bytes. Packed in k-mer chunks (bounded memory). Also writes recount_readcheck.tsv (reads counted per line vs v4 from the
    .readcheck.json files, empty where missing or unparsable; report only) and the marker recount_pack.json (line names, platforms)."""
    require_compute()
    kd = run / 'kmer'; out = C.output(kd); rc = run / 'recount'
    pw = out / 'presence_words.npy'
    pw_c2 = out / 'presence_words_c2.npy'
    marker = out / 'recount_pack.json'
    if marker.exists() and pw_c2.exists():
        b_stage.guard(marker)
    man = sorted(read_tsv(rc / 'manifest.tsv'), key=lambda x: int(x['col']))
    names = [x['sample'] for x in man]
    v4 = [s.strip() for s in open(C.KMER_NAMES) if s.strip()]
    if [int(x['col']) for x in man] != list(range(len(man))) or names != v4:
        raise ValueError(f'recount manifest ({len(names)} lines) differs from the v4 column names / order ({len(v4)} lines); '
                         f'v4 lines not in the manifest: {sorted(set(v4) - set(names))[:10]}; manifest lines not in v4: {sorted(set(names) - set(v4))[:10]}')
    src = {x['sample']: x['platform'] for x in read_tsv(C.KMER_COLSRC)}
    bad = [x['sample'] for x in man if src.get(x['sample']) != x['platform']]
    if bad:
        raise ValueError(f'{len(bad)} manifest platforms differ from the v4 column sources, e.g. {bad[:10]}')
    md5 = (kd / 'kmers.txt.md5').read_text().split()[0]
    nk = len(np.load(kd / 'kmers.npy', mmap_mode='r'))
    with (kd / 'design_summary.json').open() as f:
        nka = json.load(f)['n_assay_keys']
    if not 0 <= nka <= nk:
        raise ValueError(f'invalid two-sided assay key count {nka} for {nk} keys')
    cd = rc / 'counts'; bad = []
    for x in man:
        s = x['sample']; d = cd / f'{s}.done'; b = cd / f'{s}.bin'
        f = d.read_text().rstrip('\n').split('\t') if d.exists() else []
        if not f or f[-1] != md5:
            bad.append(f'{s}:no_done_with_whitelist_md5')
        elif f[0] != x['col'] or f[1] != s:   # C-12: the .done's col and sample must be the manifest row's
            bad.append(f'{s}:done_col_sample_{f[0]}_{f[1]}_not_{x["col"]}_{s}')
        elif not b.exists() or b.stat().st_size != nk:
            bad.append(f'{s}:bin_size_{b.stat().st_size if b.exists() else "missing"}_not_{nk}')
    if bad:
        raise ValueError(f'{len(bad)} recount lines incomplete: {bad[:20]}')
    # Older packs only have the absence mask. Validate the recount before invalidating one.
    marker.unlink(missing_ok=True)
    b_stage.guard(marker, [pw, pw_c2, b_stage.atomic(pw), b_stage.atomic(pw_c2), out / 'found.npy', out / 'recount_readcheck.tsv'])
    n = len(names); W = (n + 63) // 64
    words = np.lib.format.open_memmap(b_stage.atomic(pw), mode='w+', dtype='<u8', shape=(nk, W))
    words_c2 = np.lib.format.open_memmap(b_stage.atomic(pw_c2), mode='w+', dtype='<u8', shape=(nka, W))
    paths = [cd / f'{s}.bin' for s in names]
    # Reuse ONE chunk buffer for both count >= 1 and count >= 2 thresholds (saves up to 1.88 GiB RAM)
    chunk_len = min(PACK_CHUNK, max(nk, 1))
    raw_chunk = np.zeros((W * 64, chunk_len), dtype=np.uint8)   # rows >= n stay 0 (padding bits)
    buf = np.zeros((W * 64, chunk_len), dtype=bool)
    for s0 in range(0, nk, PACK_CHUNK):
        s1 = min(nk, s0 + PACK_CHUNK); clen = s1 - s0
        rc_ = raw_chunk[:, :clen]; m = buf[:, :clen]
        for j, p_ in enumerate(paths):   # C-11: one bounded read per line and chunk (no open memmaps)
            rc_[j] = np.fromfile(p_, dtype=np.uint8, count=clen, offset=s0)
        np.greater_equal(rc_, C.B_ABS_KMC_MIN_COUNT, out=m)
        words[s0:s1] = np.ascontiguousarray(np.packbits(m, axis=0, bitorder='little').T).view('<u8')
        c2_end = min(nka, s1)
        c2_len = max(0, c2_end - s0)
        if c2_len:
            m_c2 = buf[:, :c2_len]
            np.greater_equal(rc_[:, :c2_len], C.B_TWOSIDED_KMC_MIN_COUNT, out=m_c2)
            words_c2[s0:c2_end] = np.ascontiguousarray(np.packbits(m_c2, axis=0, bitorder='little').T).view('<u8')
    words.flush(); del words
    os.replace(b_stage.atomic(pw), pw)
    words_c2.flush(); del words_c2
    os.replace(b_stage.atomic(pw_c2), pw_c2)
    np.save(out / 'found.npy', np.ones(nk, dtype=bool))
    rows = []
    for x in man:
        p_ = cd / f"{x['sample']}.readcheck.json"
        try:
            r = json.load(open(p_)) if p_.exists() else {}
        except ValueError:   # report only: an unparsable read check is left empty, like a missing one
            r = {}
        rows.append(dict(col=x['col'], sample=x['sample'], platform=x['platform'], reads_counted_r6=r.get('reads_counted_r6', ''),
                         reads_counted_v4=r.get('reads_counted_v4', ''), ratio=r.get('ratio', '')))
    write_tsv(out / 'recount_readcheck.tsv', rows, ['col', 'sample', 'platform', 'reads_counted_r6', 'reads_counted_v4', 'ratio'])
    wjson_marker(marker, dict(names=names, platforms=[x['platform'] for x in man], n_lines=n, n_kmers=int(nk), whitelist_md5=md5,
                 presence_rule=f'r6 recount count >= {C.B_ABS_KMC_MIN_COUNT} for absence and coverage; '
                               f'>= {C.B_TWOSIDED_KMC_MIN_COUNT} for two-sided assays',
                 recount=str(rc.resolve()), lines_with_readcheck_ratio=sum(1 for r in rows if r['ratio'] not in ('', None))))
    print('packed', nk, 'k-mers x', n, 'lines', flush=True)

def panel_lines(run):
    """Panel names (C-1: the r6 recount lines, recount_pack.json), platforms (from the v4 column sources) and the assembly -> panel column map."""
    kd = run / 'kmer'
    names = json.load(open(kd / 'recount_pack.json'))['names']
    src = {x['sample']: x['platform'] for x in read_tsv(C.KMER_COLSRC)}
    platforms = np.array([src.get(s, 'unknown') for s in names])
    if set(platforms) - {'Illumina', 'Ultima'}:
        raise ValueError('Unknown sequencing platform: ' + ','.join(sorted(set(platforms) - {'Illumina', 'Ultima'})))
    named = collections.defaultdict(list)
    for i, s in enumerate(names):
        named[norm_name(s)].append(i)
    amap = {a: named[norm_name(a)][0] for a in C.assemblies() if norm_name(a) in named and len(named[norm_name(a)]) == 1}
    return names, platforms, amap

def gc_rows(kd, asm, idx):
    """Whole-genome counts (108 assemblies) of the keys idx (memory-mapped per assembly)."""
    out = np.zeros((len(idx), len(asm)), dtype=np.uint8)
    nk = len(np.load(kd / 'kmers.npy', mmap_mode='r'))
    for j, a in enumerate(asm):
        m = np.memmap(kd / 'genome_counts' / f'{a}.bin', dtype=np.uint8, mode='r')
        if len(m) != nk:
            raise ValueError('incomplete genome counts ' + a)
        out[:, j] = m[idx]
    return out

def presence_rows(kd, idx, n):
    words = np.load(kd / 'presence_words.npy', mmap_mode='r')
    return np.unpackbits(np.asarray(words[idx]).view(np.uint8), axis=1, bitorder='little')[:, :n].astype(bool)

def coverage(run):
    """B-rev6-6: effective coverage of every panel line from the control k-mers, and the panel-wide floor c0."""
    require_compute()
    kd = run / 'kmer'; out = C.output(kd)
    b_stage.guard(kd / 'absence_c0.json', [kd / 'line_coverage.tsv'])   # B-rev9-2
    asm = C.assemblies(); names, platforms, amap = panel_lines(run); n = len(names)
    ci = np.load(kd / 'control_index.npy')
    g = gc_rows(kd, asm, ci)
    keep = ci[(g == 1).all(axis=1)]                     # single-copy in every one of the 108 assemblies
    found = np.load(kd / 'found.npy', mmap_mode='r')
    pres = np.zeros((len(keep), n), bool)
    f = np.asarray(found[keep]).astype(bool)
    if f.any():
        pres[f] = presence_rows(kd, keep[f], n)
    d = pres.mean(axis=0)
    cov = np.array([BAB.invert_coverage(float(d[j]), C.B_ABS_READ_LEN[platforms[j]]) for j in range(n)])
    med = float(np.median(cov))
    rows = [dict(line=names[j], platform=platforms[j], detected_fraction=round(float(d[j]), 5), effective_coverage=round(float(cov[j]), 3)) for j in range(n)]
    write_tsv(out / 'line_coverage.tsv', rows, ['line', 'platform', 'detected_fraction', 'effective_coverage'])
    c0 = float(cov.min()) if C.B_ABS_C0_OVERRIDE is None else float(C.B_ABS_C0_OVERRIDE)
    low = sorted(rows, key=lambda r: r['effective_coverage'])
    q = {str(p): round(float(np.quantile(cov, p)), 3) for p in (0, 0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 1)}
    wjson_marker(out / 'absence_c0.json', dict(
        c0=c0, c0_rule='lowest effective coverage among the panel lines' if C.B_ABS_C0_OVERRIDE is None else 'C.B_ABS_C0_OVERRIDE (James)',
        presence_rule=f'r6 recount count >= {C.B_ABS_KMC_MIN_COUNT} per line (C-1)', read_length=C.B_ABS_READ_LEN,
        null_read_length=max(C.B_ABS_READ_LEN.values()), control_candidates=int(len(ci)), control_kmers_single_copy_in_all_108=int(len(keep)),
        control_kmers_in_table=int(f.sum()), coverage_quantiles=q, median=med,
        by_platform={p: dict(n=int((platforms == p).sum()), median=round(float(np.median(cov[platforms == p])), 3), min=round(float(cov[platforms == p].min()), 3)) for p in sorted(set(platforms))},
        lowest_20_lines=low[:20], possible_outliers_below_quarter_of_median=[r for r in low if r['effective_coverage'] < med / 4],
        note='c0 is not adjusted for outliers; outliers are reported for James (B-rev6-6)'))
    print('c0', c0, 'median', med, flush=True)

def absence(run, index, shards):
    """B-rev6-6: marker k-mers, null thresholds and per-line calls for one shard of the absence assays."""
    require_compute()
    kd = run / 'kmer'; outd = C.output(kd / 'absence'); outd.mkdir(parents=True, exist_ok=True)
    o = outd / f'shard.{index:03d}.jsonl.gz'
    b_stage.guard(o, [b_stage.atomic(o)])   # B-rev9-2: written to .part, renamed at the end
    asm = C.assemblies(); aidx = {a: i for i, a in enumerate(asm)}
    names, platforms, amap = panel_lines(run); n = len(names)
    prone = set(json.loads(sorted((run / 'calls').glob('done.*'))[0].read_text())['prone'])
    c0 = json.load(open(kd / 'absence_c0.json'))['c0']; Lnull = max(C.B_ABS_READ_LEN.values())
    offs = json.load(open(kd / 'absence_index_offsets.json')); cat = np.load(kd / 'absence_index.npy', mmap_mode='r')
    mine = sorted(offs)[index - 1::shards]
    mine_set = set(mine)
    A = {a['assay_id']: a for a in jsonlines(kd / 'assays.jsonl.gz') if a['assay_id'] in mine_set}
    alle = collections.defaultdict(list)
    for w in calls_iter(run, 'windows'):
        if w['role'] == 'GENE' and w['event_id'] in A:
            alle[w['event_id']].append(w)
    keys = np.load(kd / 'kmers.npy', mmap_mode='r'); found = np.load(kd / 'found.npy', mmap_mode='r')
    # Open the 108 assembly genome_counts memmaps ONCE per shard (instead of re-opening per assay)
    nk_all = len(keys)
    gc_maps = []
    for a_ in asm:
        mm = np.memmap(kd / 'genome_counts' / f'{a_}.bin', dtype=np.uint8, mode='r')
        if len(mm) != nk_all:
            raise ValueError('incomplete genome counts ' + a_)
        gc_maps.append(mm)
    words_abs = np.load(kd / 'presence_words.npy', mmap_mode='r')
    with gzip.open(b_stage.atomic(o), 'wt') as fh:
        for aid in mine:
            a = A[aid]; idx = np.asarray(cat[offs[aid][0]:offs[aid][1]])
            car = [aidx[x] for x in a['carriers']]; non = [aidx[x] for x in a['noncarriers']]
            g = np.empty((len(idx), len(asm)), dtype=np.uint8)
            for j_, mm in enumerate(gc_maps):
                g[:, j_] = mm[idx]
            qc = collections.Counter()
            ok = np.ones(len(idx), bool)
            m1 = (g[:, non] >= 1).any(axis=1); qc['not_in_any_intact_assembly'] = int((~m1).sum()); ok &= m1
            m2 = (g[:, car] == 0).all(axis=1) if car else np.ones(len(idx), bool); qc['in_an_absent_assembly'] = int((ok & ~m2).sum()); ok &= m2
            m3 = (g[:, non] <= 1).all(axis=1); qc['multicopy_in_an_intact_assembly'] = int((ok & ~m3).sum()); ok &= m3
            m4 = np.asarray(found[idx]).astype(bool); qc['not_in_table'] = int((ok & ~m4).sum()); ok &= m4
            mk = idx[ok]; mcodes = np.sort(np.asarray(keys[mk]))
            sm = dict(assay_id=aid, unit=a['unit'], call_scope=a['call_scope'], orientation='absence_one_sided', resolution=a['resolution'], type=a['type'],
                      member_event_ids=a['member_event_ids'], n_intact_alleles=len(alle[aid]), n_union_kmers=int(len(idx)), n_markers=int(len(mk)),
                      marker_filter=dict(qc), n_assembly_absent=len(car), n_assembly_intact=len(non), c0=c0, null_read_length=Lnull, reps=C.B_ABS_REPS)
            Ta = []
            for w in sorted(alle[aid], key=lambda w: w['site']):
                c, okc = BAB.kmer_codes(w['seq'])
                P = np.flatnonzero(okc & np.isin(c, mcodes))
                x = BAB.simulate(P, c0, Lnull, C.B_ABS_REPS, BAB.seed_of(aid, w['site']))
                Ta.append(dict(allele=w['site'], assemblies=w['assemblies'], n_marker_positions=int(len(P)), mean=round(float(x.mean()), 2),
                               T_a=BAB.lower_quantile(x, C.B_ABS_Q)))
            T = min((t['T_a'] for t in Ta), default=0)
            call = np.full(n, -1, dtype=np.int8)
            if T > 0:
                obs = np.unpackbits(np.asarray(words_abs[np.sort(mk)]).view(np.uint8), axis=1, bitorder='little')[:, :n].astype(bool).sum(axis=0)
                call = np.where(obs < T, 1, 0).astype(np.int8)
                sm['median_observed_markers'] = float(np.median(obs))
            def cnt(xs, v):   # B-results-10: the four mismatched assembly-panel pairs never enter the calibration
                return sum(1 for x in xs if x in amap and x not in C.B_MISMATCHED_PAIRS and call[amap[x]] == v)
            ca = [x for x in a['carriers'] if x not in prone]; cn = [x for x in a['noncarriers'] if x not in prone]
            sm.update(T=T, supported=int(T > 0), na_reason='' if T > 0 else 'T=0(cannot_call_even_with_0_markers_seen)',
                      alleles=Ta, n_line_absent=int((call == 1).sum()), n_line_present=int((call == 0).sum()), n_line_NA=int((call < 0).sum()),
                      asm_absent_called_absent=cnt(ca, 1), asm_absent_called_present=cnt(ca, 0), asm_intact_called_present=cnt(cn, 0), asm_intact_called_absent=cnt(cn, 1))
            fh.write(json.dumps(dict(summary=sm, call=''.join('-01'[v + 1] for v in call)), separators=(',', ':')) + '\n')
    os.replace(b_stage.atomic(o), o)
    print('absence shard', index, len(mine), 'assays', flush=True)

def absence_line_table(out, kd, names, platforms, summ, ctrl, calls):
    """B-rev8-14/15: per panel line, its effective coverage beside its absence calls, and its negative-control false
    absences (genes intact in all 108 assemblies; expected ~0)."""
    cov = {r['line']: r['effective_coverage'] for r in read_tsv(kd / 'line_coverage.tsv')}
    sup = [s for s in summ if s['supported']]; csup = [s for s in ctrl if s['supported']]
    rows = []
    for j, nm in enumerate(names):
        a = [calls[s['assay_id']][j] for s in sup]; c = [calls[s['assay_id']][j] for s in csup]
        rows.append(dict(line=nm, platform=platforms[j], effective_coverage=cov.get(nm, ''), below_c0=int(float(cov.get(nm, 99)) < C.B_ABS_C0_OVERRIDE) if C.B_ABS_C0_OVERRIDE else '',
                         absence_called_absent=sum(1 for x in a if x == 1), absence_called_present=sum(1 for x in a if x == 0), absence_NA=sum(1 for x in a if x < 0),
                         control_assays_callable=sum(1 for x in c if x >= 0), control_false_absent=sum(1 for x in c if x == 1)))
    write_tsv(out / 'absence_line_calls.tsv', rows, list(rows[0]) if rows else ['line'])
    # wide absence call matrix with the line coverage as its first row
    cols = ['assay_id', 'unit'] + list(names)
    mat = [dict(assay_id='effective_coverage', unit='', **{nm: cov.get(nm, '') for nm in names})]
    for s in sup:
        mat.append(dict(assay_id=s['assay_id'], unit=s['unit'], **{nm: ('NA' if v < 0 else str(int(v))) for nm, v in zip(names, calls[s['assay_id']])}))
    write_tsv(out / 'absence_calls_with_coverage.tsv.gz', mat, cols)

def absence_report(out, summ, c0info, ctrl=()):
    """B-rev6-6: parameters, callable vs NA, and the calibration against matched panel lines (report only)."""
    sup = [s for s in summ if s['supported']]
    tot = collections.Counter()
    for s in sup:
        for k in ('asm_absent_called_absent', 'asm_absent_called_present', 'asm_intact_called_present', 'asm_intact_called_absent'):
            tot[k] += s[k]
    write_json(out / 'absence_genotyping_report.json', dict(
        design='one-sided marker k-mers, simulated null at the panel-wide coverage floor c0 (B-rev6-6, James final)', c0=c0info,
        reps=C.B_ABS_REPS, quantile=C.B_ABS_Q, assays=len(summ), genes_callable=len(sup), genes_NA=len(summ) - len(sup),
        NA_reasons=dict(collections.Counter(s['na_reason'] for s in summ if not s['supported'])),
        calibration_matched_lines=dict(tot), note='calibration: matched panel lines of non-error-prone assemblies; report only, no gate',
        negative_control=dict(assays=len(ctrl), callable=sum(1 for s in ctrl if s['supported']), line_calls_absent=sum(s['n_line_absent'] for s in ctrl if s['supported']),
                              line_calls_present=sum(s['n_line_present'] for s in ctrl if s['supported']),
                              note='genes intact in all 108 assemblies; every absent call here is a false absence (expected ~0)')))

def panel(run):
    require_compute()
    kd = run / 'kmer'
    if not (kd / 'presence_words_c2.npy').is_file():
        raise SystemExit('two-sided presence mask missing; run b06_panel.py pack for this recount')
    out = C.output(run / 'panel')
    marker = run / 'panel.done'
    completion = f'{C.B_RULE_VERSION}:two-sided recount minimum {C.B_TWOSIDED_KMC_MIN_COUNT}\n'
    if marker.exists() and marker.read_text() != completion:
        marker.unlink()  # The old count-one panel needs to be rebuilt.
    b_stage.guard(marker, [out])   # The panel directory is this stage's own output.
    out.mkdir(parents=True, exist_ok=True)
    asm = C.assemblies(); aidx = {a: i for i, a in enumerate(asm)}
    prone = set(json.loads(sorted((run / 'calls').glob('done.*'))[0].read_text())['prone'])
    names = json.load(open(kd / 'recount_pack.json'))['names']; n = len(names)   # C-1: the r6 recount lines (pack)
    src = {x['sample']: x['platform'] for x in read_tsv(C.KMER_COLSRC)}
    platforms = np.array([src.get(s, 'unknown') for s in names])
    if set(platforms) - {'Illumina', 'Ultima'}:
        raise ValueError('Unknown sequencing platform: ' + ','.join(sorted(set(platforms) - {'Illumina', 'Ultima'})))
    named = collections.defaultdict(list)
    for i, s in enumerate(names):
        named[norm_name(s)].append(i)
    amap = {a: named[norm_name(a)][0] for a in asm if norm_name(a) in named and len(named[norm_name(a)]) == 1}
    # B-results-10 (B-results-1; James 2026-10-26): same-named assembly and panel line that are not the same genotype are
    # marked mismatched_genotype and excluded from assay concordance / support, the duplicate-background masking, the absence
    # calibration and the confirmation tables (amap_ok = matched pairs only)
    bad = set(C.B_MISMATCHED_PAIRS)
    amap_ok = {a: j for a, j in amap.items() if a not in bad}
    write_tsv(out / 'assembly_panel_mapping.tsv', [dict(assembly=a, panel_name=names[amap[a]] if a in amap else '',
                                                       status='mismatched_genotype' if a in bad and a in amap else 'matched' if a in amap else 'not_in_panel') for a in asm],
              ['assembly', 'panel_name', 'status'])
    nka = json.load(open(kd / 'design_summary.json'))['n_assay_keys']   # two-sided assay keys come first (B-rev6-6 key space)
    allk = np.load(kd / 'kmers.npy', mmap_mode='r'); keys = np.asarray(allk[:nka])
    kidx = {int(k): i for i, k in enumerate(keys)}
    words = np.load(kd / 'presence_words_c2.npy', mmap_mode='r'); found = np.load(kd / 'found.npy')
    gc = np.zeros((len(keys), len(asm)), dtype=np.uint8)
    for j, a in enumerate(asm):
        c = np.memmap(kd / 'genome_counts' / f'{a}.bin', dtype=np.uint8, mode='r')
        if len(c) != len(allk):
            raise ValueError('incomplete genome counts ' + a)
        gc[:, j] = c[:nka]
    design = collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(set)))
    for r in read_tsv(kd / 'design.tsv.gz'):
        design[r['assay_id']][r['role']][r['group']].add(kidx[encode(r['kmer'])])
    assays = [a for a in jsonlines(kd / 'assays.jsonl.gz')]
    # Track error-prone-only events and whether they are short indels (<= C.HOMOPOLYMER_MAX_INDEL = 3 bp).
    # Non-homopolymer >= 4 bp indels (e.g. tan2-b +CCACAGA, 7 bp) are not Ultima homopolymer slip errors,
    # so they use the standard >= 2 strict carriers (any platform) rule while <= 3 bp indels and any mixed-size
    # cluster containing a <= 3 bp member stay on the >= 2 strict Illumina floor (Codex-verified).
    ep_ids = set(); ep_short_ids = set()
    for e in calls_iter(run, 'events'):
        if 'error_prone_only_indel' in (e.get('flags') or []):
            ep_ids.add(e['event_id'])
            if 'ref' not in e or 'alt' not in e or max(len(e['ref']), len(e['alt'])) <= C.HOMOPOLYMER_MAX_INDEL:
                ep_short_ids.add(e['event_id'])
    # Byte popcount LUT for fast n_present counting directly on packed <u8 words (padding bits >= n are 0)
    _POPCNT = np.array([bin(b).count('1') for b in range(256)], dtype=np.int32)
    W_words = words.shape[1]
    summaries = []; calls = {}; kept_rows = []; abs_summ = []
    for p_ in sorted((kd / 'absence').glob('shard.*.jsonl.gz')):   # B-rev6-6 absence calls (b06_panel.py absence)
        for x in jsonlines(p_):
            calls[x['summary']['assay_id']] = np.array(['-01'.index(ch) - 1 for ch in x['call']], dtype=np.int8); abs_summ.append(x['summary'])
    for a in assays:
        aid = a['assay_id']
        if a['type'] in ABS_TYPES:
            if aid not in calls:
                raise ValueError('missing absence result ' + aid)
            continue
        car = set(a['carriers']); non = set(a['noncarriers']); unc = set(a['uncertain']); reasons = {}
        groups = list(design[aid].get('ALT', {}).values())
        for x in sorted(non):
            present = sum(bool((gc[list(ids), aidx[x]] > 0).any()) for ids in groups)
            if groups and present / len(groups) >= C.ALT_CONFLICT_FRACTION:
                non.discard(x); unc.add(x); reasons[x] = 'alt_kmers_in_putative_noncarrier'
        cidx = [aidx[x] for x in sorted(car)]; nidx = [aidx[x] for x in sorted(non)]
        subidx = [aidx[x] for x in a.get('subtype_exclusion_carriers', [])]
        mats = {}; info = collections.Counter(); duplicated = set()
        for role in ('ALT', 'REF'):
            rows = []
            for group, ids in sorted(design[aid][role].items()):
                mask_w = np.zeros(W_words, dtype='<u8'); used = False
                for i in sorted(ids):
                    info[role + '_designed'] += 1
                    good, bad = (cidx, nidx) if role == 'ALT' else (nidx, cidx)
                    if role == 'ALT' and subidx and gc[i, subidx].max(initial=0) > 0:
                        info['shared_junction_requires_family'] += 1; continue
                    ok = P.specificity(gc[i], good, bad, require_good=not (role == 'ALT' and a.get('synthetic_alt')))   # B-results-97
                    if not ok:
                        info[role + '_not_specific'] += 1; continue
                    if not found[i]:
                        info[role + '_not_in_table'] += 1; continue
                    w_i = np.asarray(words[i])
                    n_pres = int(_POPCNT[w_i.view(np.uint8)].sum())
                    if role == 'ALT' and n_pres >= C.KMER_ALT_MAXLINES:
                        info['ALT_nearly_universal'] += 1; continue
                    duplicated.update(asm[j] for j in np.flatnonzero(gc[i] > 1))
                    info[role + '_in_table'] += 1; mask_w |= w_i; used = True
                    kept_rows.append(dict(assay_id=aid, role=role, group=group, table_index=i, n_present=n_pres))
                if used:
                    rows.append(np.unpackbits(mask_w.view(np.uint8), bitorder='little')[:n].astype(bool))
            mats[role] = np.array(rows, dtype=bool).reshape((-1, n))
        call, strict, pa, pr = P.call_groups(mats['ALT'], mats['REF'], platforms, a['homopolymer_status'], a['hp_long'])
        for x in duplicated:
            if x in amap_ok:
                call[amap_ok[x]] = -1; strict[amap_ok[x]] = False
            reasons[x] = 'multicopy_assay_background'
        car -= duplicated; non -= duplicated; unc |= duplicated
        mi = [amap_ok[x] for x in sorted(car) if x in amap_ok]
        ep_assay = bool(a.get('member_event_ids')) and all(m in ep_ids for m in a['member_event_ids'])
        ep_short_assay = ep_assay and any(m in ep_short_ids for m in a['member_event_ids'])
        ci = [amap_ok[x] for x in (car if ep_assay else car - prone) if x in amap_ok]; ni = [amap_ok[x] for x in non - prone if x in amap_ok]
        good = len(car) if ep_assay else len(car - prone)
        hp_assay = any('homopolymer_indel_not_scored' in (fl or '') for fl in a.get('flags', []))
        # Require >= 2 strict Illumina carriers for homopolymer assays AND short (<= 3 bp) error-prone-only indels
        # (including mixed-size clusters containing any <= 3 bp member); non-HP >= 4 bp indels (e.g. tan2-b) use >= 2 any platform.
        st = P.support(call, strict, platforms, ci, ni, a['type'], good, len(mats['ALT']), len(mats['REF']), is_indel=a['is_indel'],
                       hp=hp_assay or ep_short_assay, matched_carriers=mi)
        calls[aid] = call
        summaries.append(dict(assay_id=aid, unit=a['unit'], call_scope=a['call_scope'], orientation=a['orientation'], resolution=a['resolution'],
                              type=a['type'], member_event_ids=a['member_event_ids'], is_indel=int(a['is_indel']), large_insertion=int(a['large_insertion']),
                              n_assembly_carriers=len(a['carriers']), n_assembly_noncarriers=len(a['noncarriers']), n_nonprone_carriers=good,
                              gALT=len(mats['ALT']), gREF=len(mats['REF']), n_line_ALT=int((call == 1).sum()), n_line_REF=int((call == 0).sum()),
                              n_line_unresolved=int((call < 0).sum()), call_rate=float((call >= 0).mean()), homopolymer_status=a['homopolymer_status'],
                              hp_long=a['hp_long'], homopolymer_indel_assay=int(hp_assay), error_prone_indel_assay=int(ep_assay), flags=a['flags'], excluded_duplicate_assemblies=sorted(duplicated), assay_unknown_reasons=reasons,
                              kmer_qc=dict(info), **st))
    write_tsv(out / 'assay_panel.tsv', summaries, list(summaries[0]) if summaries else ['assay_id'])
    # B-results-10: absence calibration recomputed here from the absence calls with the mismatched pairs excluded (the
    # absence shards need not be rerun for this)
    abyid = {a['assay_id']: a for a in assays}
    for sm in abs_summ:
        a = abyid.get(sm['assay_id'])
        if a is None:
            continue
        cl = calls[sm['assay_id']]
        def cnt(xs, v):
            return sum(1 for x in xs if x in amap_ok and cl[amap_ok[x]] == v)
        ca = [x for x in a['carriers'] if x not in prone]; cn = [x for x in a['noncarriers'] if x not in prone]
        sm.update(asm_absent_called_absent=cnt(ca, 1), asm_absent_called_present=cnt(ca, 0), asm_intact_called_present=cnt(cn, 0), asm_intact_called_absent=cnt(cn, 1))
    ctrl = [x for x in abs_summ if x['type'] == 'gene_absent_control']
    # B-results-98: absence candidates (absent-type presence call, no LoF absence row) are saved for C and kept out of the
    # current absence table, calibration and matrices
    cand = [x for x in abs_summ if x['type'] == 'gene_absent_candidate']
    write_tsv(out / 'absence_candidate_panel.tsv', cand, list(cand[0]) if cand else ['assay_id'])
    abs_summ = [x for x in abs_summ if x['type'] not in ('gene_absent_control', 'gene_absent_candidate')]
    write_tsv(out / 'absence_panel.tsv', abs_summ, list(abs_summ[0]) if abs_summ else ['assay_id'])
    write_tsv(out / 'absence_negative_control.tsv', ctrl, list(ctrl[0]) if ctrl else ['assay_id'])
    absence_report(out, abs_summ, json.load(open(kd / 'absence_c0.json')), ctrl)
    absence_line_table(out, kd, names, platforms, abs_summ, ctrl, calls)
    summaries = summaries + abs_summ   # absence assays enter the gene matrices (absent = 1); controls never do
    write_tsv(out / 'assay_kmers.tsv.gz', kept_rows, ['assay_id', 'role', 'group', 'table_index', 'n_present'])
    order = sorted(calls)
    np.save(out / 'assay_calls.npy', np.stack([calls[x] for x in order]) if order else np.empty((0, n), np.int8))
    write_json(out / 'assay_rows.json', order); write_json(out / 'panel_names.json', names)
    # gene-level LoF matrices (B-results-60, b_panel_lib.pool): 1 = ALT at any supported assay; 0 = REF at >= 1 supported assay
    # and ALT at none; NA = no supported assay callable for the line
    # Index summaries by unit once (eliminates O(N_units x N_assays) quadratic scans across 30k units x 150k assays)
    by_unit = collections.defaultdict(list)
    for s in summaries:
        by_unit[s['unit']].append(s)
    T = {u['unit_id']: u for u in json.load(gzip.open(run / 'templates/templates.json.gz'))['units']}
    for scopes, fname in ((('lof_calls',), 'panel_gene_matrix_v4.tsv.gz'), (ABSENCE_SCOPES, 'panel_gene_matrix_v4_association.tsv.gz')):
        units = sorted({s['unit'] for s in summaries if s['call_scope'] in scopes})
        mat = []; gsum = []
        for unit in units:
            usum = by_unit[unit]
            sup = [s for s in usum if s['supported']]
            lofcalls = [calls[s['assay_id']] for s in sup]
            v = P.pool(lofcalls, n)
            mat.append(dict(gene=unit.split('#')[0], unit=unit, template_basis=T[unit]['template_basis'], product=T[unit]['product'], n_supported_assays=len(sup), **{nm: ('NA' if x < 0 else str(int(x))) for nm, x in zip(names, v)}))
            gsum.append(dict(unit=unit, template_basis=T[unit]['template_basis'], n_assays=len(usum), n_supported_assays=len(sup),
                             n_line_LoF=int((v == 1).sum()), n_line_nonLoF=int((v == 0).sum()), n_line_NA=int((v < 0).sum()),
                             absence_assay_supported=sum(s['orientation'] == 'absence_one_sided' for s in sup)))
        write_tsv(out / fname, mat, ['gene', 'unit', 'template_basis', 'product', 'n_supported_assays'] + names)
        write_tsv(out / fname.replace('.tsv.gz', '_summary.tsv'), gsum, ['unit', 'template_basis', 'n_assays', 'n_supported_assays', 'n_line_LoF', 'n_line_nonLoF', 'n_line_NA', 'absence_assay_supported'])
    b_stage.finish(marker, completion)
    print(len(summaries), 'assays;', sum(s['supported'] for s in summaries), 'supported', flush=True)

if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('mode', choices=['design', 'counts', 'designcheck', 'pack', 'coverage', 'absence', 'panel']); p.add_argument('run'); p.add_argument('--index', type=int)
    a = p.parse_args(); run = C.output(a.run)
    if a.mode == 'design': design(run)
    elif a.mode == 'counts': counts(run, a.index)
    elif a.mode == 'designcheck': design_check(run)   # B-results-100
    elif a.mode == 'pack': pack(run)   # C-1
    elif a.mode == 'coverage': coverage(run)
    elif a.mode == 'absence': absence(run, a.index, C.B_ABS_SHARDS)
    else: panel(run)
