#!/usr/bin/env python3
"""Workflow A Step 7 (v3.9): outgroup-anchored scan for conserved syntenic orthogroups missing in BTx623.

Changes from v3.8:
  - V39-3 (unannotated_in_BTx623 identity floor): require >= 1 intact full-length miniprot hit
    (cov >= 0.90, no frameshift, no stop) with identity >= 0.70 on the SAME hit. Full-length intact
    hits with identity < 0.70 route explicitly to unresolved_partial (present_low_identity) rather
    than unannotated_in_BTx623 or candidate_loss_orf_broken.
  - Simplification: drops v38_paths / cv6lib_cache theater; explicit --out / --pgids CLI args.
  - Efficiency (Codex-verified):
    * Drop unused ginfo dict and read only required columns of combBed.txt and Sbicolor_pangenes.txt.gz.
    * Filter allBlast chunks to candidate query IDs before sorting (cuts loader time ~2.6x and RAM ~2.6x).
    * Skip redundant second model_and_projection() call on 1-ortholog extension rows (saves 109 MAFFT+miniprot runs).
"""
import argparse
import collections
import gzip
import importlib
import io
import os
import statistics
import sys
import tempfile
import traceback
from multiprocessing import Pool
from pathlib import Path

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cv6lib as L
import ancestral_v3_3 as A

WD = L.BASE + '/work/genespace'
V38_CATS = ('not_qualifying(<3_intact_species_and_not_maize+Miscanthus)', 'absent_in_Andropogoneae_too')
PAD = 2000
ARRAY_WIN = 25
UNANNOTATED_MIN_ID = 0.70
GROUP_RANK = {'Msinensis': 0, 'Zmays': 1, 'Sviridis': 2, 'Phallii': 2, 'Ufusca': 2, 'Pvaginatum': 2, 'Claxum': 3, 'Osativa': 4}

# Globals initialized in main() before Pool fork so workers inherit read-only state via COW.
OUT = ''
O4 = None
SB_BY_ORD = {}
SB_OG_ORDS = collections.defaultdict(list)
ALLB = {}
SB_FA = None

COLS = ['model_id', 'pgID', 'og', 'category', 'category_if_not_array', 'alignment_in_interval', 'n_intact_species', 'intact_species',
        'andropogoneae_members',
        'members', 'proj_chr', 'proj_start', 'proj_end', 'proj_len', 'left_flank_gene', 'right_flank_gene',
        'left_flank_is_anchor', 'right_flank_is_anchor', 'interpChr', 'interpOrd', 'btx623_same_og_nearby',
        'miniprot_max_cov', 'miniprot_best_identity', 'miniprot_species_intact_full', 'miniprot_species_disrupted',
        'mm2_consensus', 'mm2_best_transcript', 'best_btx623_hit', 'best_btx623_hit_n_members', 'best_btx623_hit_bits',
        'best_btx623_hit_pid', 'best_btx623_hit_loc', 'best_btx623_hit_in_interval', 'sb_nonsyntenic_ortholog',
        'ancestral_cds_len', 'ancestral_n_exons', 'flags', 'relocated_copy_candidate',
        'consensus_source', 'consensus_species', 'consensus_n_species', 'consensus_cds_len', 'consensus_orf_intact',
        'v38_interval_miniprot_max_cov', 'v38_interval_miniprot_species_intact_full', 'v38_flags']

EXTRA_REC_COLS = ['category', 'consensus_source']


def sbfa():
    global SB_FA
    if SB_FA is None:
        SB_FA = L.Faidx(f'{L.GEN}/Sbicolor.fa')
    return SB_FA


def load_sb_bed():
    bed = pd.read_csv(f'{WD}/results/combBed.txt', sep='\t',
                      usecols=['genome', 'id', 'chr', 'start', 'end', 'ord', 'og', 'noAnchor'],
                      dtype={'genome': str, 'id': str, 'chr': str, 'og': str, 'noAnchor': str},
                      keep_default_na=False)
    sb = bed[bed['genome'] == 'Sbicolor'].copy()
    for c in ('start', 'end', 'ord'):
        sb[c] = pd.to_numeric(sb[c]).astype(int)
    sb = sb.sort_values('ord')
    for r in sb.itertuples(index=False):
        SB_BY_ORD[int(r.ord)] = r
        SB_OG_ORDS[r.og].append((r.chr, int(r.ord), r.id))


def interval(chrom, o):
    if o in ('', None) or chrom in ('', None):
        return None
    o = float(o)
    lo_o, hi_o = int(o // 1), int(-(-o // 1))
    left = right = None
    k = lo_o
    while k > lo_o - 200:
        r = SB_BY_ORD.get(k)
        if r is not None and r.chr == chrom and (k < o or k == lo_o):
            left = r
            break
        k -= 1
    k = hi_o if hi_o > o else hi_o + 1
    while k < hi_o + 200:
        r = SB_BY_ORD.get(k)
        if r is not None and r.chr == chrom:
            right = r
            break
        k += 1
    if left is None and right is None:
        return None
    lo = left.end if left is not None else right.start - 50000
    hi = right.start if right is not None else left.end + 50000
    if hi < lo:
        lo, hi = hi, lo
    return dict(chr=chrom, start=max(1, int(lo) - PAD), end=int(hi) + PAD,
                left_gene=left.id if left is not None else '', right_gene=right.id if right is not None else '',
                left_is_anchor=(str(left.noAnchor).upper() == 'FALSE') if left is not None else '',
                right_is_anchor=(str(right.noAnchor).upper() == 'FALSE') if right is not None else '')


def candidate_entries(want=None):
    pg = pd.read_csv(f'{WD}/pangenes/Sbicolor_pangenes.txt.gz', sep='\t',
                     usecols=['pgID', 'genome', 'id', 'flag', 'interpChr', 'interpOrd', 'og'],
                     dtype=str, keep_default_na=False)
    cols = {c: pg[c].tolist() for c in ('pgID', 'genome', 'id', 'flag', 'interpChr', 'interpOrd', 'og')}
    G, F, I = cols['genome'], cols['flag'], cols['id']
    groups = collections.defaultdict(list)
    for i, k in enumerate(cols['pgID']):
        if want is not None and k not in want:
            continue
        groups[k].append(i)
    out = []
    for pgid in sorted(groups):
        ix = groups[pgid]
        if any(G[i] == 'Sbicolor' and F[i] in ('PASS', 'array') for i in ix):
            continue
        syn = [i for i in ix if G[i] != 'Sbicolor' and F[i] in ('PASS', 'array')]
        if not A.default_def_ok({G[i] for i in syn}):
            continue
        out.append(dict(pgID=pgid, interpChr=cols['interpChr'][ix[0]], interpOrd=cols['interpOrd'][ix[0]],
                        og=cols['og'][ix[0]],
                        members=[(G[i], I[i], F[i]) for i in syn],
                        sb_nsortho=[I[i] for i in ix if G[i] == 'Sbicolor' and F[i] == 'NSOrtho']))
    return out


def load_allblast(candidate_gids_by_sp=None):
    """Chunk-filtered deterministic best BTx623 hit per outgroup gene (bitScore desc, BTx623 gene ID asc)."""
    for sp in L.OUTGROUPS:
        want = candidate_gids_by_sp.get(sp) if candidate_gids_by_sp is not None else None
        if want is not None and not want:
            ALLB[sp] = {}
            continue
        p = None
        for x, y in (('Sbicolor', sp), (sp, 'Sbicolor')):
            f = f'{WD}/syntenicHits/{x}_vs_{y}.allBlast.txt.gz'
            if os.path.exists(f):
                p = (f, x == 'Sbicolor')
        best = {}
        sb_first = p[1]
        usecols = ['id1', 'id2', 'bitScore', 'pid', 'chr1', 'start1', 'isSyntenic'] if sb_first else \
                  ['id1', 'id2', 'bitScore', 'pid', 'chr2', 'start2', 'isSyntenic']
        with gzip.open(p[0], 'rt') as fh:
            hdr = fh.readline().rstrip('\n').split('\t')
            idx = {c: hdr.index(c) for c in usecols}
            i_sb = idx['id1' if sb_first else 'id2']
            i_og = idx['id2' if sb_first else 'id1']
            i_chr = idx['chr1' if sb_first else 'chr2']
            i_st = idx['start1' if sb_first else 'start2']
            i_bs = idx['bitScore']
            i_pid = idx['pid']
            i_syn = idx['isSyntenic']
            for line in fh:
                t = line.rstrip('\n').split('\t')
                og = t[i_og]
                if want is not None and og not in want:
                    continue
                bs = float(t[i_bs])
                sb = t[i_sb]
                cur = best.get(og)
                # Keep highest bitScore; break ties by smallest BTx623 gene ID ascending (V38-14)
                if cur is None or bs > cur[1] or (bs == cur[1] and sb < cur[0]):
                    best[og] = (sb, bs, t[i_pid], f'{t[i_chr]}:{t[i_st]}', t[i_syn])
        ALLB[sp] = best


def best_btx_hits(members):
    res = []
    for sp, gid, _ in members:
        h = ALLB.get(sp, {}).get(gid)
        if h:
            res.append((sp, gid) + h)
    return res


def best_hit_columns(members, iv):
    bh = best_btx_hits(members)
    if not bh:
        return {}
    c = collections.Counter(x[2] for x in bh)
    top, n = c.most_common(1)[0]
    bs = max((x for x in bh if x[2] == top), key=lambda x: (float(x[3]), float(x[4]), x[0], x[1]))
    in_iv = ''
    if iv:
        chrom, pos = bs[5].rsplit(':', 1)
        in_iv = int(chrom == iv['chr'] and iv['start'] <= int(float(pos)) <= iv['end'])
    return dict(best_btx623_hit=top, best_btx623_hit_n_members=f'{n}/{len(bh)}', best_btx623_hit_bits=bs[3],
                best_btx623_hit_pid=bs[4], best_btx623_hit_loc=bs[5], best_btx623_hit_in_interval=in_iv)


def model_and_projection(e, orthos, iv, do_mm2=True):
    trunc = ''
    best_mm = {}
    with tempfile.TemporaryDirectory(dir=OUT) as td:
        model = A.build_model(e['pgID'], orthos, td)
        if model is None:
            return None, None, best_mm, trunc
        if iv is None:
            return model, dict(alns={}, feats=[], chrom=''), best_mm, trunc
        span = iv['end'] - iv['start'] + 1
        lo, hi = iv['start'], iv['end']
        if span > 2_000_000:
            trunc = 'projected_interval_gt_2Mb_truncated_to_center'
            mid = (lo + hi) // 2
            lo, hi = mid - 1_000_000, mid + 1_000_000
        proj = A.project(model, sbfa(), iv['chr'], lo, hi, td, offset_name='interval')
        if do_mm2:
            # Reuse the target FASTA written by A.project (td/target.fa) instead of re-fetching and re-writing
            t = td + '/target.fa'
            if not os.path.exists(t):
                open(t, 'w').write(f">interval\n{sbfa().fetch(iv['chr'], lo, hi)}\n")
            q = td + '/q.fa'
            with open(q, 'w') as f:
                f.write(f">consensus\n{model['cons_cds']}\n")
                for o in orthos[:6]:
                    tx = O4.TX[o['species']].get(o['gene'])
                    if tx:
                        f.write(f">{o['species']}|{o['gene']}\n{tx}\n")
            r = L.run([L.TOOLS + '/minimap2', '-x', 'splice', '-t', '1', '--secondary=no', '-c', t, q])
            for line in r.stdout.splitlines():
                c = line.split('\t')
                cov = (int(c[3]) - int(c[2])) / int(c[1])
                ident = int(c[9]) / max(1, int(c[10]))
                if c[0] not in best_mm or cov > best_mm[c[0]][0]:
                    best_mm[c[0]] = (cov, ident)
    return model, proj, best_mm, trunc


def orf_intact(cds):
    p = L.translate(cds)
    return int(cds[:3] == 'ATG' and len(cds) % 3 == 0 and p.endswith('*') and '*' not in p[:-1])


def mark_consensus(row, model, source):
    row.update(consensus_source=source, consensus_species=','.join(model['species']), consensus_n_species=model['n_species'],
               consensus_cds_len=len(model['cons_cds']), consensus_orf_intact=orf_intact(model['cons_cds']))


def closest_ortholog(orthos):
    return min(orthos, key=lambda o: (GROUP_RANK[o['species']], -len(o['cds']), L.PRIORITY.index(o['species']), o['gene']))


def interval_classify(model, proj, best_mm):
    """V39-3: require identity >= UNANNOTATED_MIN_ID (0.70) on the SAME intact full-length hit for unannotated_in_BTx623.
    Full-length intact hits with identity < 0.70 route explicitly to unresolved_partial (present_low_identity)."""
    alns = proj['alns']
    sp_of = lambda n: n.split('|')[0]
    intact_sp_all = sorted({sp_of(n) for n, a in alns.items() if a['cov'] >= 0.9 and not a['frameshift'] and not a['stopcodon']})
    intact_sp_id = sorted({sp_of(n) for n, a in alns.items()
                           if a['cov'] >= 0.9 and not a['frameshift'] and not a['stopcodon'] and a['identity'] >= UNANNOTATED_MIN_ID})
    disrupted_sp = sorted({sp_of(n) for n, a in alns.items() if a['cov'] >= 0.5 and (a['frameshift'] or a['stopcodon'])})
    max_cov = max([a['cov'] for a in alns.values()] or [0])
    best_id = max([a['identity'] for a in alns.values()] or [0])
    cmm = best_mm.get('consensus')
    stats = dict(miniprot_max_cov=round(max_cov, 3), miniprot_best_identity=best_id,
                 miniprot_species_intact_full=','.join(intact_sp_id), miniprot_species_disrupted=','.join(disrupted_sp),
                 mm2_consensus=f'cov={cmm[0]:.2f};id={cmm[1]:.2f}' if cmm else '',
                 mm2_best_transcript=max((f'{k}:cov={v[0]:.2f};id={v[1]:.2f}' for k, v in best_mm.items() if k != 'consensus'),
                                         key=lambda s: float(s.split('cov=')[1].split(';')[0]), default=''),
                 ancestral_cds_len=len(model['cons_cds']), ancestral_n_exons=len(model['exons']))
    if intact_sp_id:
        align = 'present_unannotated'
        cat = 'unannotated_in_BTx623'
    elif intact_sp_all:
        # Full-length intact hit(s) exist but none reaches identity >= 0.70: do not call unannotated or broken
        align = 'present_low_identity'
        cat = 'unresolved_partial'
    elif max_cov >= 0.5:
        align = 'present_broken' if disrupted_sp else 'present_partial'
        cat = 'candidate_loss_orf_broken' if A.default_def_ok(disrupted_sp) or not intact_sp_all else 'unresolved_partial'
    elif max_cov >= 0.1 or (cmm and cmm[0] >= 0.1):
        align = 'fragmentary'
        cat = 'candidate_loss_fragmentary'
    else:
        align = 'absent'
        cat = 'candidate_loss_absent'
    return stats, align, cat, intact_sp_id, max_cov


def extension(row, e, orthos, iv, near, cat0, andro_members):
    if not orthos:
        row['consensus_source'] = 'none:no_intact_ortholog'
        return row, None, None
    try:
        model, proj, best_mm, trunc = model_and_projection(e, orthos, iv, do_mm2=iv is not None)
        if model is None:
            row['consensus_source'] = 'none:no_model'
            return row, None, None
        fl = []
        moved = False
        if iv is not None:
            stats, align, cat, intact_sp, max_cov = interval_classify(model, proj, best_mm)
            row['v38_interval_miniprot_max_cov'] = round(max_cov, 3)
            row['v38_interval_miniprot_species_intact_full'] = ','.join(intact_sp)
            if cat == 'unannotated_in_BTx623':
                moved = True
                row['andropogoneae_members'] = ','.join(sorted(andro_members))
                row.update(stats)
                row['alignment_in_interval'] = align
                if near:
                    row['category'] = 'tandem_array_copy_number_difference'
                    row['category_if_not_array'] = cat
                else:
                    row['category'] = cat
                if trunc:
                    row['flags'] = trunc
                fl.append(f'moved_from:{cat0}')
        else:
            fl.append('no_projected_interval(model_only)')
        if trunc and not moved:
            fl.append(trunc)
        nsp = len({o['species'] for o in orthos})
        if nsp < 3:
            o = closest_ortholog(orthos)
            # Reuse the model/projection already built when orthos has only 1 member (avoids 109 redundant runs)
            if len(orthos) > 1:
                m1, p1, _, _ = model_and_projection(e, [o], iv, do_mm2=False)
                if m1 is None:
                    row['consensus_source'] = 'none:no_model'
                    row['v38_flags'] = ';'.join(fl)
                    return row, None, None
                model, proj = m1, p1
            mark_consensus(row, model, f"v3_8_extension:closest_species_ortholog({o['species']}|{o['gene']})")
            fl.append('intact_species_available=' + row['intact_species'])
            if moved:
                row.update(ancestral_cds_len=len(model['cons_cds']), ancestral_n_exons=len(model['exons']))
        else:
            mark_consensus(row, model, 'v3_8_extension')
        row['v38_flags'] = ';'.join(fl)
        return row, model, proj
    except Exception:
        row['consensus_source'] = 'none:error'
        row['v38_flags'] = 'error:' + traceback.format_exc().replace('\n', ' | ')
        return row, None, None


def process(e):
    try:
        iv = interval(e['interpChr'], e['interpOrd'])
        entries = [(sp, g) for sp, g, _ in e['members']]
        ilen = {(sp, g): len(O4.CDS[sp][g]) for sp, g in entries if O4.QC[sp][g]['intact'] == '1'}
        orthos = []
        mem_status = []
        prots = [(f'{sp}|{g}', L.translate(O4.CDS[sp][g])[:-1]) for sp, g in
                 sorted(entries, key=lambda x: L.PRIORITY.index(x[0])) if O4.QC[sp][g]['intact'] == '1']
        for sp, g in entries:
            cds = O4.CDS[sp][g].upper()
            corr = ''
            if O4.QC[sp][g]['intact'] == '1':
                st = O4.structure_from_model(sp, g, cds)
                st['cds'] = cds
            else:
                qs = [x for x in prots if not x[0].startswith(sp + '|')]
                st = O4.genomic_rescue(sp, g, qs) if qs else None
                if st is None:
                    st = O4.tx_orf_rescue(sp, g)
                if st is not None:
                    corr = st.pop('rescue')
            ok = 0
            if st is not None and O4.intact_seq(st['cds']):
                others = [v for (s2, g2), v in ilen.items() if s2 != sp]
                ref = statistics.median(others) if others else len(st['cds'])
                ok = int(O4.RATIO_LO <= len(st['cds']) / ref <= O4.RATIO_HI)
            mem_status.append(f'{sp}:{g}:{"intact" if ok else "broken"}{"(" + corr + ")" if corr else ""}')
            if ok:
                orthos.append(dict(species=sp, gene=g, **st))
        nsp = len({o['species'] for o in orthos})
        row = dict(model_id=f"Sbicolor_pg{e['pgID']}", pgID=e['pgID'], og=e['og'], n_intact_species=nsp,
                   intact_species=','.join(sorted({o['species'] for o in orthos}, key=L.PRIORITY.index)),
                   members=';'.join(mem_status), sb_nonsyntenic_ortholog=','.join(e['sb_nsortho']),
                   interpChr=e['interpChr'], interpOrd=e['interpOrd'])
        if iv:
            row.update(proj_chr=iv['chr'], proj_start=iv['start'], proj_end=iv['end'], proj_len=iv['end'] - iv['start'] + 1,
                       left_flank_gene=iv['left_gene'], right_flank_gene=iv['right_gene'],
                       left_flank_is_anchor=iv['left_is_anchor'], right_flank_is_anchor=iv['right_is_anchor'])
        near = [gid for c, o, gid in SB_OG_ORDS.get(e['og'], []) if c == e['interpChr'] and abs(o - float(e['interpOrd'])) <= ARRAY_WIN]
        row['btx623_same_og_nearby'] = ','.join(near)
        row.update(best_hit_columns(e['members'], iv))
        andro_members = {sp for sp, g, _ in e['members'] if sp in L.ANDRO}
        if not A.default_def_ok({o['species'] for o in orthos}):
            row['category'] = 'not_qualifying(<3_intact_species_and_not_maize+Miscanthus)'
            return extension(row, e, orthos, iv, near, row['category'], andro_members)
        row['andropogoneae_members'] = ','.join(sorted(andro_members))
        if not andro_members:
            row['category'] = 'absent_in_Andropogoneae_too'
            return extension(row, e, orthos, iv, near, row['category'], andro_members)
        if near:
            row['category'] = 'tandem_array_copy_number_difference'
        if not iv:
            row.setdefault('category', 'no_projected_interval')
            return row, None, None
        model, proj, best_mm, trunc = model_and_projection(e, orthos, iv, do_mm2=True)
        if model is None:
            row.setdefault('category', 'no_model')
            return row, None, None
        if trunc:
            row['flags'] = trunc
        mark_consensus(row, model, 'v3_7')
        stats, align, cat, _, _ = interval_classify(model, proj, best_mm)
        row.update(stats)
        row['alignment_in_interval'] = align
        if row.get('category') == 'tandem_array_copy_number_difference':
            row['category_if_not_array'] = cat
        else:
            row['category'] = cat
        if row.get('best_btx623_hit') and row.get('best_btx623_hit_in_interval') == 0 and cat.startswith('candidate_loss'):
            row['flags'] = (row.get('flags', '') + ';best_hit_elsewhere(possible_translocated_copy)').strip(';')
        return row, model, proj
    except Exception:
        return dict(pgID=e['pgID'], category='error', flags=traceback.format_exc().replace('\n', ' | ')), None, None


def relocated(row):
    why = []
    try:
        if str(row.get('best_btx623_hit_in_interval', '')) != '1' and row.get('best_btx623_hit') and float(row.get('best_btx623_hit_pid') or 0) >= 80:
            why.append(f"best_hit_elsewhere_pid={row['best_btx623_hit_pid']}")
    except ValueError:
        pass
    if row.get('proj_len') not in (None, '') and int(row['proj_len']) > 100000:
        why.append(f"imprecise_interval_gt_100kb({row['proj_len']})")
    return ('yes:' + ','.join(why)) if why else ''


def write_model(pid, model, proj, fm, fp, fc, S6, category, source):
    dummy = io.StringIO()
    bm, bp, bc = io.StringIO(), io.StringIO(), io.StringIO()
    S6.ALN_SAVE = S6.ALN
    S6.ALN = OUT + '/aln'
    try:
        S6.write_gene.__globals__['SB_QC'].setdefault(pid, dict(transcript='', prot_len='', intact=''))
        S6.write_gene(pid, model, proj, 'outgroup_anchored', {}, {}, bm, bp, dummy, bc)
    finally:
        S6.ALN = S6.ALN_SAVE
    tail = f'\t{category}\t{source}\n'
    for buf, out in ((bm, fm), (bp, fp)):
        for line in buf.getvalue().splitlines():
            out.write(line + tail)
    for line in bc.getvalue().splitlines():
        fc.write((line + f' category={category} consensus_source={source}' if line.startswith('>') else line) + '\n')


def main():
    global OUT, O4
    ap = argparse.ArgumentParser(description='Workflow A Step 7 (v3.9)')
    ap.add_argument('--out', required=True, help='Output directory (must not be a frozen release dir)')
    ap.add_argument('--pgids', help='Optional file of pgIDs to restrict to (for local testing)')
    ap.add_argument('--nproc', type=int, default=int(os.environ.get('NPROC', 20)))
    args = ap.parse_args()
    out_p = Path(args.out).resolve()
    if any(out_p.name.startswith(p) for p in ('outputs_v3_7', 'outputs_v3_8', 'step7_v3_7', 'step7_v3_8')):
        raise SystemExit(f'Refusing to write into frozen/earlier directory: {out_p}')
    OUT = str(out_p)
    os.makedirs(OUT + '/aln', exist_ok=True)
    O4 = importlib.import_module('04_orthologs')
    O4.OUT = OUT + '/tmp_step4_rescue'
    os.makedirs(O4.OUT, exist_ok=True)

    load_sb_bed()
    want = set(Path(args.pgids).read_text().split()) if args.pgids else None
    ents = candidate_entries(want)
    gids_by_sp = collections.defaultdict(set)
    for e in ents:
        for sp, gid, _ in e['members']:
            gids_by_sp[sp].add(gid)
    load_allblast(gids_by_sp)
    sys.stderr.write(f'{len(ents)} candidate pan-gene entries\n')

    os.environ['V37_OUT'] = OUT + '/s6_import'
    S6 = importlib.import_module('06_ancestral_v3_7')
    with Pool(args.nproc) as pool, \
            open(f'{OUT}/outgroup_anchored_missing_in_btx623.tsv', 'w') as ft, \
            open(f'{OUT}/missing_ancestral_model.tsv', 'w') as fm, \
            open(f'{OUT}/missing_btx623_projection.tsv', 'w') as fp, \
            open(f'{OUT}/missing_ancestral_consensus_cds.fa', 'w') as fc:
        ft.write('\t'.join(COLS) + '\n')
        fm.write('\t'.join(S6.MODEL_COLS + EXTRA_REC_COLS) + '\n')
        fp.write('\t'.join(S6.PROJ_COLS + EXTRA_REC_COLS) + '\n')
        for row, model, proj in pool.imap(process, ents, chunksize=5):
            row['relocated_copy_candidate'] = relocated(row)
            ft.write('\t'.join(str(row.get(c, '')) for c in COLS) + '\n')
            if model is not None:
                write_model(f"Sbicolor_pg{row['pgID']}", model, proj, fm, fp, fc, S6, row['category'], row['consensus_source'])


if __name__ == '__main__':
    main()
