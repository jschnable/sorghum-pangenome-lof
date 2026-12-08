#!/usr/bin/env python3
"""Step 5: per-gene support tier + assemble gene_support.tsv.

Tiers (rice excluded from tiers; reported separately):
  conserved            intact syntenic ortholog in >=1 of {Zmays, Msinensis} AND >=1 of
                       {Sviridis, Phallii, Ufusca, Pvaginatum, Claxum}
  andropogoneae_only   intact syntenic orthologs in BOTH Zmays and Msinensis (James Q2/J2), none in the
                       other panicoids; a single Andropogoneae species alone is 'weak'
  panicoid_non_andropogoneae  (extra, see README/QUESTIONS) intact syntenic orthologs in >=2 other
                       panicoid species but in neither maize nor Miscanthus
  weak                 everything else with some support: exactly one non-Andropogoneae panicoid
                       species with an intact syntenic ortholog, or syntenic orthologs that are all
                       broken, or non-syntenic hits / unannotated syntenic-region hits only
  sorghum_specific     no ortholog or category 2/4 hit in any non-rice outgroup
"""
import sys, os, collections
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
import cv6lib as L

S3 = L.BASE + '/work/step3'; S4 = L.BASE + '/work/step4'; OUT = os.environ.get('CV6_STEP5_OUT', L.BASE + '/work/step5')
os.makedirs(OUT, exist_ok=True)
calls = L.read_tsv(S3 + '/syn_calls.tsv')
pc = {(r['gene'], r['species']): r for r in L.read_tsv(S3 + '/projected_calls.tsv')}
orth = collections.defaultdict(list)
for r in L.read_tsv(S4 + '/orthologs.tsv'):
    orth[(r['gene'], r['species'])].append(r)
models = L.load_models('Sbicolor')
qc = {r['gene']: r for r in L.read_tsv(f'{L.STD}/Sbicolor.qc.tsv')}
pg = pd.read_csv(L.BASE + '/work/genespace/pangenes/Sbicolor_pangenes.txt.gz', sep='\t', dtype=str, keep_default_na=False)
pgid = pg[(pg['genome'] == 'Sbicolor')].groupby('id')['pgID'].apply(lambda x: ','.join(sorted(set(x)))).to_dict()

by_gene = collections.defaultdict(dict)
for r in calls: by_gene[r['gene']][r['species']] = r

SHORT = {'1': '1_syntenic_ortholog', '2': '2_syntenic_region_unannotated_hit', '3': '3_syntenic_region_gene_absent',
         '4': '4_nonsyntenic_hit_only', '5': '5_nothing'}
rows = []
for g in sorted(by_gene, key=lambda x: (models[x]['chr'].zfill(3) if models[x]['chr'].isdigit() else models[x]['chr'], models[x]['gene_start'])):
    m = models[g]; d = by_gene[g]
    row = dict(gene=g, chr=m['chr'], start=m['gene_start'], end=m['gene_end'], strand=m['strand'],
               btx623_transcript=m['transcript'], btx623_model_qc_intact=qc[g]['intact'], pangene_id=pgid.get(g, ''))
    intact_sp = set(); syn_sp = set(); amb = []; unannot_sp = set()
    for sp in L.OUTGROUPS:
        r = d[sp]
        if r['orthologs']:
            cat = SHORT['1']
            ors = orth.get((g, sp), [])
            flags = [o['intact'] for o in ors]
            if any(f == '1' for f in flags): intact_sp.add(sp)
            syn_sp.add(sp)
            row[f'{sp}_orthologs'] = r['orthologs']
            row[f'{sp}_intact'] = ','.join(flags)
            row[f'{sp}_corrections'] = ','.join(f"{o['ortholog']}:{o['correction']}" for o in ors if o['correction'])
            row[f'{sp}_length_ratio'] = ','.join(o['length_ratio'] for o in ors)
            row[f'{sp}_evidence'] = r['evidence']
        else:
            p = pc.get((g, sp), {})
            cat = p.get('category', '')
            ua = [o for o in orth.get((g, sp), []) if o['correction'] == 'unannotated_intact' and o['intact'] == '1']
            if ua:   # James Q6: full-length intact ORF in the projected syntenic interval
                intact_sp.add(sp); syn_sp.add(sp); unannot_sp.add(sp)
            row[f'{sp}_orthologs'] = ','.join(o['ortholog'] for o in ua); row[f'{sp}_intact'] = ','.join('unannotated_intact' for o in ua)
            row[f'{sp}_corrections'] = ''
            row[f'{sp}_length_ratio'] = ''; row[f'{sp}_evidence'] = p.get('tool', '')
            row[f'{sp}_unannotated_hit'] = ' '.join(x for x in [p.get('interval_used', ''), 'mm2tx[' + p.get('mm2_tx', '') + ']',
                                                                 'mm2cds[' + p.get('mm2_cds', '') + ']', 'miniprot[' + p.get('miniprot', '') + ']']
                                                    if x) if p.get('interval_used') else ''
        row[f'{sp}_status'] = cat
        row[f'{sp}_copies'] = f"{r['n_copies']}/{r['expected_copies']}"
        row[f'{sp}_cn_status'] = r['cn_status']
        row[f'{sp}_blocks'] = r['blocks']
        row[f'{sp}_projected_interval'] = r['projected_intervals']
        row[f'{sp}_best_nonsyn_hit'] = r['best_nonsyn_hit']
        row[f'{sp}_flags'] = r['flags']
        if r['flags']: amb.append(f'{sp}:{r["flags"]}')
        if r['cn_status'] == 'excess': amb.append(f'{sp}:copy_number_excess({r["n_copies"]}>{r["expected_copies"]})')
    other = any(row[f'{sp}_status'].startswith(('2', '4')) for sp in L.OUTGROUPS if sp != L.RICE)

    def tier_of(isp, ssp):
        an_ = isp & set(L.ANDRO); ot_ = isp & set(L.PANICOID_OTHER)
        if an_ and ot_: return 'conserved'
        if an_ == set(L.ANDRO): return 'andropogoneae_only'          # James Q2: both maize and Miscanthus
        if not an_ and len(ot_) >= 2: return 'panicoid_non_andropogoneae'
        if ssp - {L.RICE} or other: return 'weak'
        return 'sorghum_specific'
    an = sorted(intact_sp & set(L.ANDRO), key=L.PRIORITY.index)
    ot = sorted(intact_sp & set(L.PANICOID_OTHER), key=L.PRIORITY.index)
    syn_nonrice = syn_sp - {L.RICE}
    row['tier_without_unannotated_intact'] = tier_of(intact_sp - unannot_sp, syn_sp - unannot_sp)
    row['unannotated_intact_species'] = ','.join(sorted(unannot_sp, key=L.PRIORITY.index))
    tier = tier_of(intact_sp, syn_sp)
    if other and not syn_nonrice:
        row['tier_note'] = 'no syntenic ortholog; unannotated syntenic-region or non-syntenic hits exist'
    row['tier'] = tier
    row['n_species_intact_syntenic_nonrice'] = len(an) + len(ot)
    row['andropogoneae_intact'] = ','.join(an); row['other_panicoid_intact'] = ','.join(ot)
    rs = row[f'{L.RICE}_status']
    row['rice'] = ('deep_conserved_intact' if L.RICE in intact_sp else
                   'syntenic_ortholog_not_intact' if rs.startswith('1') else
                   'unannotated_syntenic_hit' if rs.startswith('2') else
                   'absent_in_syntenic_region' if rs.startswith('3') else
                   'nonsyntenic_hit_only' if rs.startswith('4') else 'nothing')
    row['ambiguity_flags'] = ';'.join(amb)
    rows.append(row)
front = ['gene', 'chr', 'start', 'end', 'strand', 'btx623_transcript', 'btx623_model_qc_intact', 'tier', 'tier_note',
         'tier_without_unannotated_intact', 'unannotated_intact_species',
         'n_species_intact_syntenic_nonrice', 'andropogoneae_intact', 'other_panicoid_intact', 'rice', 'ambiguity_flags', 'pangene_id']
per = []
for sp in L.OUTGROUPS:
    per += [f'{sp}_{k}' for k in ('status', 'orthologs', 'intact', 'corrections', 'length_ratio', 'evidence', 'copies',
                                  'cn_status', 'blocks', 'projected_interval', 'unannotated_hit', 'best_nonsyn_hit', 'flags')]
df = pd.DataFrame(rows)
for c in front + per:
    if c not in df.columns: df[c] = ''
df[front + per].to_csv(OUT + '/gene_support.tsv', sep='\t', index=False)
print(df['tier'].value_counts().to_string())
ch = df[df['tier'] != df['tier_without_unannotated_intact']]
print('genes changing tier because of unannotated_intact (Q6):', len(ch))
print(pd.crosstab(ch['tier_without_unannotated_intact'], ch['tier']).to_string())
cnt = collections.Counter(sp for x in ch['unannotated_intact_species'] for sp in x.split(',') if sp)
print('by species (genes changing tier with an unannotated_intact ortholog in that species):', dict(cnt))
cnt2 = collections.Counter(sp for x in df['unannotated_intact_species'] for sp in x.split(',') if sp)
print('all unannotated_intact orthologs by species:', dict(cnt2))
