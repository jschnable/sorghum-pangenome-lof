#!/usr/bin/env python3
"""Build Supplementary_Data_2_accessions_phenotypes_PCs_v4.csv (+ _v4_CHANGES_cells.tsv) from the v3 file.
The v3 and original files are read only.

Rows: the 916 v4 VCF lines in v4 VCF / k-mer-table column order, then the 9 lines dropped in v4 and PI576337
(already out of v3), flagged in_v4_916 = 0.
Changes relative to v3:
  - v4 panel columns: in_v4_916, v4_panel_decision, v4_panel_reason, v4_vcf_source_type, v4_vcf_het_edit;
  - sequencing metadata of the 5 swapped lines re-pointed to the reads now behind their calls;
  - vcf_platform_group / vcf_read_source / kmer_column_* / kmer_vs_vcf_minority_rate / depth columns from v4 sources
    (renamed *_v4; v3 columns of the same content dropped, as their values are now superseded);
  - kmer_PC1-5 and marker_PC1-5 replaced with the v4 PCs (v4_patch/pca_v4, gemma_v4_lab/relatedness/pca1M);
  - added: seed L*, a*, b* BLUEs (NE2021 sufficient N, NE2025) and the v4 Y1 / SbLAC14 / Tan1 / Tan2 allele calls.
Every changed cell of a v3 row is logged (vcf_sample_id, column, old, new, reason)."""
import sys
from pathlib import Path
_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import COMMON_DATA_DIR, DATA_DIR  # noqa: E402
import pandas as pd
W = str(DATA_DIR) + '/'; V = W + 'v4_downstream/'; I = V + 'suppdata2_v4/inputs/'
CD = str(COMMON_DATA_DIR / 'Markers' / 'Sorghum') + '/'
v3 = pd.read_csv(W + 'Supplementary_Data_2_accessions_phenotypes_PCs_v3.csv', dtype=str, keep_default_na=False)
cs = pd.read_csv(I + 'kmers_table_v4_column_sources.tsv', sep='\t', dtype=str, keep_default_na=False)
smp = pd.read_csv(CD + 'sorghum_916genotypes_filtered_v4.samples.tsv', sep='\t', dtype=str, keep_default_na=False).set_index('v4_name')
dec = pd.read_csv(W + 'ultima_qc_panel_decisions.tsv', sep='\t', dtype=str, keep_default_na=False).set_index('sample')
plat = pd.read_csv(V + 'paper_figures/section1/data/sample_platform.tsv', sep='\t', dtype=str).set_index('sample')
dq = pd.read_csv(V + 'paper_figures/section1/data/depth_qc.tsv', sep='\t').set_index('sample')
kpc = pd.read_csv(I + 'kmer_pca_5PCs_916.txt', sep='\t').set_index('IID')
mpc = pd.read_csv(I + 'marker_pca1M_916.eigenvec', sep=' ', header=None, index_col=0).drop(columns=1)
mpc.columns = [f'PC{i}' for i in range(1, mpc.shape[1] + 1)]
lab = {yr: pd.read_csv(f, sep='\t').set_index('genotype') for yr, f in
       (('2021', W + 'blues_seed_traits/NE2021_Lab/NE2021_seed_Lab_BLUEs.tsv'), ('2025', W + 'blues_seed_traits/NE2025_VIBE/NE2025_seed_Lab_BLUEs.tsv'))}
ind = pd.read_csv(V + 'paper_figures/section3/results_v4/allele_indicators_916.tsv', sep='\t', dtype=str).set_index('line')
tan = pd.read_csv(V + 'paper_figures/section3/tan1_tan2/results_v4/tan_calls_916.tsv', sep='\t', dtype=str, keep_default_na=False).set_index('line')

assert list(cs['sample']) == list(smp.index) and len(cs) == 916
o = v3.set_index('vcf_sample_id', drop=False)
log = []
def setv(r, col, new, why):
    old = r.get(col, '')
    if str(old) != str(new):
        if col in v3.columns: log.append((r['vcf_sample_id'], col, old, new, why))
        r[col] = new

SWAP = {  # sequencing metadata for the reads now behind the v4 calls of the 5 swapped lines
    'PI576385': dict(sequencing_platform='Illumina', sequencing_source='Boatwright et al. 2022 (PRJEB50066)', restore_illumina=True),
    'PI534087': dict(sequencing_platform='Ultima', sequencing_source='Ultima July 2025 delivery (426983)'),
    'PI533859': dict(sequencing_platform='Ultima', sequencing_source='Ultima July 2025 delivery (427451)'),
    'SC0249': dict(sequencing_platform='Ultima', sequencing_source='Ultima July 2025 delivery (427190)'),
    'PI576335': dict(sequencing_platform='Ultima', sequencing_source='Ultima 2026 resequencing batch (444379)', instrument='Ultima (instrument not recorded)'),
}
DROP_V3 = ['vcf_platform_group_v3', 'vcf_read_source_v3', 'kmer_column_platform_v3_1', 'kmer_column_status_v3_1',
           'kmer_read_source_v3_1', 'kmer_files_counted_v3_1', 'kmer_reads_counted_v3_1', 'kmer_vs_vcf_minority_rate',
           'vcf_calls_meanDP', 'vcf_calls_medianDP', 'vcf_calls_frac_sites_DP_ge3', 'vcf_calls_DP_source', 'kmer_column_depth_x', 'kmer_column_depth_source']
rows = []
for _, c in cs.iterrows():
    s = c['sample']; r = o.loc[s].to_dict()
    r['in_v4_916'] = '1'
    d = dec.loc[s] if s in dec.index else None
    r['v4_panel_decision'] = d['action'] if d is not None else 'keep (no Ultima QC action)'
    r['v4_panel_reason'] = d['reason'] if d is not None else ''
    r['v4_vcf_source_type'] = smp.loc[s, 'source_type']; r['v4_vcf_het_edit'] = smp.loc[s, 'edit']
    p = plat.loc[s]; r['vcf_platform_group_v4'] = p['platform_group']
    r['vcf_read_source_v4'] = c['vcf_read_source'] if c['vcf_v3_decision'] == 'v4 swap' else r['vcf_read_source_v3']
    r['kmer_column_platform_v4'] = c['platform']; r['kmer_column_status_v4'] = c['kmer_status']
    r['kmer_read_source_v4'] = c['original_read_source']; r['kmer_files_counted_v4'] = c['files_counted']
    r['kmer_reads_counted_v4'] = c['reads_counted']; r['kmer_vs_v4vcf_minority_rate'] = c['kmer_vs_vcf_minority_rate']
    q = dq.loc[s]
    if s in SWAP:
        r['vcf_calls_meanDP_v4'] = r['vcf_calls_medianDP_v4'] = r['vcf_calls_frac_sites_DP_ge3_v4'] = ''
        r['vcf_calls_DP_source_v4'] = 'not measured for the swapped library'
    else:
        r['vcf_calls_meanDP_v4'] = r['vcf_calls_meanDP']; r['vcf_calls_medianDP_v4'] = r['vcf_calls_medianDP']
        r['vcf_calls_frac_sites_DP_ge3_v4'] = r['vcf_calls_frac_sites_DP_ge3']; r['vcf_calls_DP_source_v4'] = r['vcf_calls_DP_source']
    r['kmer_column_depth_x_v4'] = f'{q.kmer_depth_x:.2f}'
    for i in range(1, 6):
        setv(r, f'kmer_PC{i}', f'{kpc.loc[s, f"PC{i}"]:.8g}', 'v4 k-mer PCs (v4_patch/pca_v4/kmer_pca_5PCs_916.txt)')
        setv(r, f'marker_PC{i}', f'{mpc.loc[s, f"PC{i}"]:.8g}', 'v4 marker PCs (gemma_v4_lab/relatedness/pca1M), GEMMA covariates')
    if s in SWAP:
        w = SWAP[s]; why = f'v4 swap: calls now from {c["vcf_read_source"]}'
        if w.get('restore_illumina'):
            for a, b in (('BioProject', 'alternative_Illumina_BioProject'), ('BioSample', 'alternative_Illumina_BioSample'),
                         ('sequencing_run_accessions', 'alternative_Illumina_run_accessions')):
                setv(r, a, r[b], why); setv(r, b, '', why)
            setv(r, 'public_read_accession_status', 'Known', why); setv(r, 'sequencing_instrument', 'Illumina (as in Boatwright et al. 2022)', why)
        else:
            for a in ('BioProject', 'BioSample', 'sequencing_run_accessions'): setv(r, a, '', why)
            setv(r, 'public_read_accession_status', 'Not identified in supplied records', why)
            setv(r, 'sequencing_instrument', w.get('instrument', 'UG 100 Solaris'), why)
        setv(r, 'sequencing_platform', w['sequencing_platform'], why); setv(r, 'sequencing_source', w['sequencing_source'], why)
        setv(r, 'provenance_evidence', f'v4 panel decision (ultima_qc_panel_decisions.tsv): {dec.loc[s, "action"]}', why)
        # PI576385 and PI533859 are back on the library of the original analysis; PI576335 moved off it
        chg = '1' if (r['in_original_869'] == '1' and s not in ('PI576385', 'PI533859')) else '0'
        setv(r, 'genotypes_changed_since_original', chg, why); setv(r, 'kmer_column_changed_since_original', chg, why)
    for yr in ('2021', '2025'):
        for t in 'Lab':
            v = lab[yr][f'seed_{t}_NE{yr}'].get(s) if s in lab[yr].index else None
            r[f'seed_{t}_NE{yr}_BLUE'] = '' if v is None or pd.isna(v) else f'{v:.6g}'
    a = ind.loc[s]
    r['Y1_allele_class'] = a['y1_class_v2']; r['Y1_anyLoF'] = a['y1_anyLoF']
    lac = [k[6:] for k in ind.columns if k.startswith('lac14_') and k != 'lac14_anyLoF' and a[k] == '1']
    r['SbLAC14_LoF_allele'] = ';'.join(lac); r['SbLAC14_anyLoF'] = a['lac14_anyLoF']
    t = tan.loc[s]
    r['Tan1_status'] = t['Tan1_status']; r['Tan1_LoF_alleles'] = t['Tan1_LoF_alleles']
    r['Tan2_status'] = t['Tan2_status']; r['Tan2_LoF_alleles'] = t['Tan2_LoF_alleles']
    notes = [x for x in r['v3_note'].split('; ') if x and not (s in ('PI576385', 'PI533859') and ('replaced' in x or 'recounted' in x or 'refer to the old' in x))]
    if s in SWAP: notes.append(f'v4: library swapped ({c["kmer_status"]}); VCF and k-mer column both from {c["vcf_read_source"]}')
    if smp.loc[s, 'edit'] in ('recode', 'blank'):
        notes.append(f'v4: heterozygous VCF calls {"majority-recoded" if smp.loc[s, "edit"] == "recode" else "set to missing"} (segregating seed lot); k-mer column unedited')
    r['v4_note'] = '; '.join(notes)
    rows.append(r)

V4 = set(cs['sample'])
for s in [x for x in v3['vcf_sample_id'] if x not in V4]:
    r = o.loc[s].to_dict(); r['in_v4_916'] = '0'
    if s in dec.index:
        r['v4_panel_decision'] = dec.loc[s, 'action']; r['v4_panel_reason'] = dec.loc[s, 'reason']
        r['v4_note'] = 'Removed from the v4 panel (Ultima QC). Phenotypes kept; no v4 genotypes, PCs or allele calls.'
    else:
        r['v4_panel_decision'] = 'not in v3 or v4'; r['v4_panel_reason'] = r['v3_note']
        r['v4_note'] = 'Not in v3 or v4. Phenotypes kept; no genotypes.'
    for i in range(1, 6):
        setv(r, f'kmer_PC{i}', '', 'line not in v4: no v4 PCs'); setv(r, f'marker_PC{i}', '', 'line not in v4: no v4 PCs')
    for yr in ('2021', '2025'):
        for t in 'Lab':
            v = lab[yr][f'seed_{t}_NE{yr}'].get(s) if s in lab[yr].index else None
            r[f'seed_{t}_NE{yr}_BLUE'] = '' if v is None or pd.isna(v) else f'{v:.6g}'
    log.append((s, '(row)', '', 'flagged', 'line not in the v4 916-line panel'))
    rows.append(r)

df = pd.DataFrame(rows).fillna('')
ID = ['accession', 'vcf_sample_id', 'kmer_sample_ids', 'kmer_sample_id_original', 'input_sample_id', 'in_v4_916', 'in_v3_925', 'in_original_869',
      'v4_panel_decision', 'v4_panel_reason', 'v4_vcf_source_type', 'v4_vcf_het_edit', 'v3_vcf_decision',
      'genotypes_changed_since_original', 'kmer_column_changed_since_original', 'phenotype_line_not_in_v3', 'v3_note', 'v4_note']
SEQ = list(v3.columns[v3.columns.get_loc('sequencing_platform'):v3.columns.get_loc('alternative_Illumina_run_accessions') + 1])
NEWSEQ = ['vcf_platform_group_v4', 'vcf_read_source_v4', 'kmer_column_platform_v4', 'kmer_column_status_v4', 'kmer_read_source_v4',
          'kmer_files_counted_v4', 'kmer_reads_counted_v4', 'kmer_vs_v4vcf_minority_rate',
          'vcf_calls_meanDP_v4', 'vcf_calls_medianDP_v4', 'vcf_calls_frac_sites_DP_ge3_v4', 'vcf_calls_DP_source_v4', 'kmer_column_depth_x_v4']
PHENO = list(v3.columns[v3.columns.get_loc('seed_color_PC1'):v3.columns.get_loc('disease_GWAS_model_input') + 1])
LAB = [f'seed_{t}_NE{yr}_BLUE' for yr in ('2021', '2025') for t in 'Lab']
PCS = [f'kmer_PC{i}' for i in range(1, 6)] + [f'marker_PC{i}' for i in range(1, 6)]
ALL = ['Y1_allele_class', 'Y1_anyLoF', 'SbLAC14_LoF_allele', 'SbLAC14_anyLoF', 'Tan1_status', 'Tan1_LoF_alleles', 'Tan2_status', 'Tan2_LoF_alleles']
ORIG = list(v3.columns[v3.columns.get_loc('used_in_seed_PC1_GWAS'):v3.columns.get_loc('chr9_lead_kmer_absence_dosage') + 1])
TAIL = ['later_v3_sample_status', 'later_v3_sample_notes']
cols = ID + SEQ + NEWSEQ + PHENO + LAB + PCS + ALL + ORIG + TAIL
missing = set(v3.columns) - set(cols) - set(DROP_V3)
assert not missing, missing
df = df[cols]
chk = df[df.vcf_sample_id.isin(v3.vcf_sample_id)].set_index('vcf_sample_id')[PHENO + ORIG]
assert (chk == o.loc[chk.index, PHENO + ORIG]).all().all()
df.to_csv(W + 'Supplementary_Data_2_accessions_phenotypes_PCs_v4.csv', index=False)
pd.DataFrame(log, columns=['vcf_sample_id', 'column', 'old_value', 'new_value', 'reason']).to_csv(
    W + 'Supplementary_Data_2_accessions_phenotypes_PCs_v4_CHANGES_cells.tsv', sep='\t', index=False)
print(df.shape, df.in_v4_916.value_counts().to_dict(), 'logged cells', len(log))
print(df[df.in_v4_916 == '1'].sequencing_platform.value_counts().to_dict(), df[df.in_v4_916 == '1'].vcf_platform_group_v4.value_counts().to_dict())
