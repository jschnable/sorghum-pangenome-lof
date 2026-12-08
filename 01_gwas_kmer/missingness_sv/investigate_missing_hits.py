#!/usr/bin/env python3
"""Deep investigation of high-missingness PANICLE GWAS hits.

Tests whether strong signals created/amplified by major-allele imputation at high-missingness
markers reflect:
  (A) Biological PAV / structural deletion / divergent haplotype:
      - `is_missing` itself associates with phenotype (even restricted to REF vs MISSING),
      - survives controlling for sequencing platform (Ultima 2025 / Ultima 2026 / Illumina) + meanDP,
      - shows high missingness even in high-depth (>=20x) Illumina samples,
      - and correlates with missingness of neighboring SNPs within +-5 kb (contiguous deletion/haplotype block).
  (B) Technical platform/depth confounding (missingness driven by Ultima vs Illumina or low sample DP).
  (C) Complete-case power loss when missing lines behave like REF (imputing missing -> 0 restores N
      without non-random phenotype shift in MISSING vs REF), OR low-MQ/ExcessHet calling artifact.
"""
import os, sys, gc, glob, subprocess, tempfile
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize_scalar

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from paths import DATA_DIR, VCF_916, data_path, ensure_lib_on_path

ensure_lib_on_path()

BASE = str(DATA_DIR)
VCF = str(VCF_916)
SUPP = str(data_path('Supplementary_Data_2_accessions_phenotypes_PCs_v5.csv'))
OUT_DIR = str(data_path('gwas_panicle_lab_v24_20261114', 'missingness_investigation'))
os.makedirs(OUT_DIR, exist_ok=True)

import lmm_panicle as LP
from sorghum_stats import lmm_wald_reml


def query_vcf_gt_info(marker_df):
    uniq = marker_df[['CHROM', 'POS', 'REF', 'ALT']].drop_duplicates().copy()
    uniq['CHROM'] = uniq['CHROM'].astype(str)
    uniq['POS'] = uniq['POS'].astype(int)
    with tempfile.NamedTemporaryFile('w', suffix='.tsv', delete=False) as tf:
        for c, p in uniq[['CHROM', 'POS']].drop_duplicates().sort_values(['CHROM', 'POS']).itertuples(index=False):
            tf.write(f'{c}\t{p}\n')
        reg_path = tf.name
    try:
        samps = subprocess.check_output(['bcftools', 'query', '-l', VCF], text=True).strip().splitlines()
        fmt = '%CHROM\t%POS\t%REF\t%ALT\t%INFO/DP\t%INFO/MQ\t%INFO/QD\t%INFO/ExcessHet\t%INFO/InbreedingCoeff[\t%GT]\n'
        out = subprocess.check_output(['bcftools', 'query', '-R', reg_path, '-f', fmt, VCF], text=True)
    finally:
        os.unlink(reg_path)
    want = set(zip(uniq['CHROM'], uniq['POS'], uniq['REF'], uniq['ALT']))
    gt_map, info_map = {}, {}
    for line in out.splitlines():
        parts = line.split('\t')
        key = (parts[0], int(parts[1]), parts[2], parts[3])
        if key not in want:
            continue
        def fnum(s):
            return np.nan if s == '.' else float(s)
        info_map[key] = dict(info_dp=fnum(parts[4]), info_mq=fnum(parts[5]), info_qd=fnum(parts[6]),
                             info_exhet=fnum(parts[7]), info_inb=fnum(parts[8]))
        vals = parts[9:]
        gt = np.full(len(vals), np.nan, dtype=float)
        for j, g in enumerate(vals):
            if g in ('0/0', '0|0'): gt[j] = 0.0
            elif g in ('0/1', '1/0', '0|1', '1|0'): gt[j] = 1.0
            elif g in ('1/1', '1|1'): gt[j] = 2.0
        gt_map[key] = gt
    return samps, gt_map, info_map


def neighbor_missingness_block(chrom, pos, target_miss):
    """Measure how many SNPs within +-5 kb share correlated missingness (r > 0.5) -> PAV/deletion signature."""
    lo = max(1, int(pos) - 5000)
    hi = int(pos) + 5000
    cmd = ['bcftools', 'query', '-r', f'{chrom}:{lo}-{hi}', '-f', '%POS[\t%GT]\n', VCF]
    out = subprocess.check_output(cmd, text=True)
    corrs = []
    n_hi_miss_nb = 0
    for line in out.splitlines():
        parts = line.split('\t')
        p2 = int(parts[0])
        if p2 == int(pos):
            continue
        m2 = np.array([1.0 if g in ('./.', '.|.', '.') else 0.0 for g in parts[1:]], dtype=float)
        if m2.mean() > 0.20:
            n_hi_miss_nb += 1
        if m2.std() > 1e-8 and target_miss.std() > 1e-8:
            corrs.append(float(np.corrcoef(target_miss, m2)[0, 1]))
    n_r05 = sum(1 for c in corrs if c >= 0.5)
    n_r07 = sum(1 for c in corrs if c >= 0.7)
    max_r = max(corrs) if corrs else np.nan
    return len(corrs), n_hi_miss_nb, n_r05, n_r07, round(max_r, 3) if np.isfinite(max_r) else np.nan


def main():
    meta = pd.read_csv(SUPP, low_memory=False)
    meta = meta[meta['in_v4_916'].astype(str).str.lower().isin(['true', '1', 'yes'])].copy()
    meta['vcf_sample_id'] = meta['vcf_sample_id'].astype(str)
    meta = meta.drop_duplicates('vcf_sample_id').set_index('vcf_sample_id')

    # Read precomputed tables from previous run (or rebuild if needed)
    lab_all = pd.read_csv(f'{OUT_DIR}/lab6_sig_with_missingness.tsv', sep='\t')
    t37_all = pd.read_csv(f'{OUT_DIR}/traits37_leads_with_missingness.tsv', sep='\t')

    # Pick 1-Mb locus leads among >20% missing hits in Lab6 + all >20% missing leads in 37-trait
    lab_hi = lab_all[lab_all['miss_rate'] > 0.20].sort_values('MLM_P')
    lab_hi_leads = []
    for tr, g in lab_hi.groupby('trait'):
        kept = []
        for row in g.itertuples(index=False):
            if all(not (row.CHROM == k.CHROM and abs(row.POS - k.POS) <= 1_000_000) for k in kept):
                kept.append(row)
        lab_hi_leads.extend(kept)
    lab_hi_leads_df = pd.DataFrame(lab_hi_leads)
    t37_hi = t37_all[t37_all['miss_rate'] > 0.20].sort_values('MLM_P')

    comb = pd.concat([
        lab_hi_leads_df[['CHROM', 'POS', 'REF', 'ALT']],
        t37_hi[['CHROM', 'POS', 'REF', 'ALT']],
    ], ignore_index=True).drop_duplicates()
    print(f'Querying VCF GT + INFO for {len(comb)} unique >20%-missing locus leads...')
    samps, gt_map, info_map = query_vcf_gt_info(comb)
    samp_idx = {s: i for i, s in enumerate(samps)}

    # Neighbor block stats for each unique locus lead
    nb_stats = {}
    for r in comb.itertuples(index=False):
        key = (str(r.CHROM), int(r.POS), str(r.REF), str(r.ALT))
        gt = gt_map[key]
        nb_stats[key] = neighbor_missingness_block(r.CHROM, r.POS, np.isnan(gt).astype(float))
    print(f'Computed +-5 kb neighbor missingness block correlations for {len(nb_stats)} markers.')

    PHENO_LAB = str(data_path('gwas_panicle_lab_v24_20261114', 'pheno_lab6_v24.tsv'))
    PHENO_37 = str(data_path('gwas_panicle_v24_20261114', 'pheno_37traits_v24.tsv'))

    results = []
    # Process ONE suite at a time and clear LP caches between suites so RAM stays <= 13 GB!
    for suite, df_suite, pf in [
        ('lab6_raw', lab_hi_leads_df, PHENO_LAB),
        ('traits37_int', t37_hi, PHENO_37),
    ]:
        grouped = defaultdict(list)
        for r in df_suite.itertuples(index=False):
            grouped[(r.trait, int(r.CHROM))].append(r)
        print(f'\n--- Processing {suite}: {len(df_suite)} leads across {len(grouped)} (trait, chr) groups ---', flush=True)
        for (tr, chrom), rows in sorted(grouped.items()):
            ids, y, W, K = LP.load(tr, chrom, pheno_file=pf)
            idx_in_vcf = np.array([samp_idx[s] for s in ids])
            plat = meta.reindex(ids)['vcf_platform_group_v4'].fillna('Unknown').values
            is_u25 = (plat == 'Ultima 2025').astype(float)
            is_u26 = (plat == 'Ultima 2026').astype(float)
            is_ultima = ((plat == 'Ultima 2025') | (plat == 'Ultima 2026')).astype(float)
            mean_dp = pd.to_numeric(meta.reindex(ids)['vcf_calls_meanDP_v4'], errors='coerce').values
            mean_dp_imp = np.where(np.isfinite(mean_dp), mean_dp, np.nanmedian(mean_dp))
            W_tech = np.column_stack([W, is_u25, is_u26, (mean_dp_imp - mean_dp_imp.mean()) / (mean_dp_imp.std() + 1e-8)])

            for r in rows:
                key = (str(r.CHROM), int(r.POS), str(r.REF), str(r.ALT))
                gt = gt_map[key][idx_in_vcf]
                info = info_map[key]
                n_nb, n_hi_nb, n_r05, n_r07, max_nb_r = nb_stats[key]
                is_m = np.isnan(gt).astype(float)
                called = ~np.isnan(gt)
                n0 = int((gt == 0).sum()); n1 = int((gt == 1).sum()); n2 = int((gt == 2).sum()); nm = int(is_m.sum())
                maj = 0.0 if n0 >= n2 else 2.0
                gt_imp0 = np.where(np.isnan(gt), maj, gt)
                gt_mean = np.where(np.isnan(gt), np.nanmean(gt), gt)

                y_ref = float(np.mean(y[gt == 0])) if n0 else np.nan
                y_alt = float(np.mean(y[gt == 2])) if n2 else np.nan
                y_miss = float(np.mean(y[is_m == 1])) if nm else np.nan

                ult_miss = float(is_ultima[is_m == 1].mean()) if nm else np.nan
                ult_called = float(is_ultima[called].mean()) if called.any() else np.nan
                ill_hi_dp = (plat == 'Illumina') & (mean_dp >= 20)
                miss_rate_ill_hi = float(is_m[ill_hi_dp].mean()) if ill_hi_dp.any() else np.nan
                miss_rate_ult = float(is_m[is_ultima == 1].mean()) if (is_ultima == 1).any() else np.nan
                dp_miss_samp = float(np.nanmedian(mean_dp[is_m == 1])) if nm else np.nan
                dp_call_samp = float(np.nanmedian(mean_dp[called])) if called.any() else np.nan

                n_imp, b_imp, se_imp, p_imp, h2_imp = lmm_wald_reml(y, W, K, gt_imp0)
                _, b_mean, se_mean, p_mean, _ = lmm_wald_reml(y, W, K, gt_mean)
                n_cc, b_cc, se_cc, p_cc, _ = lmm_wald_reml(y, W, K, gt)
                _, b_m_all, se_m_all, p_m_all, _ = lmm_wald_reml(y, W, K, is_m)
                ref_or_m = np.where((gt == 0) | (is_m == 1), is_m, np.nan)
                n_rm, b_m_ref, se_m_ref, p_m_ref, _ = lmm_wald_reml(y, W, K, ref_or_m)
                _, b_m_adj, se_m_adj, p_m_adj, _ = lmm_wald_reml(y, W_tech, K, is_m)
                _, b_mr_adj, se_mr_adj, p_mr_adj, _ = lmm_wald_reml(y, W_tech, K, ref_or_m)
                _, b_imp_adj, _, p_imp_adj, _ = lmm_wald_reml(y, W_tech, K, gt_imp0)
                gt_c = np.where(called, gt - np.nanmean(gt), 0.0)
                _, _, _, p_joint2, _ = lmm_wald_reml(y, W, K, np.column_stack([gt_c, is_m]))
                _, b_gt_giv_m, _, p_gt_giv_m, _ = lmm_wald_reml(y, np.column_stack([W, is_m]), K, gt_c)
                _, b_m_giv_gt, _, p_m_giv_gt, _ = lmm_wald_reml(y, np.column_stack([W, gt_c]), K, is_m)

                # Classification
                if (p_cc < 1e-6) and (p_m_ref > 0.05):
                    mech = 'TRUE_CALLED_ALLELE_MISS_NEUTRAL'
                elif (p_m_ref < 1e-4) and (p_mr_adj < 1e-4) and (n_r07 >= 2):
                    mech = 'BIOLOGICAL_PAV_OR_STRUCTURAL_BLOCK'
                elif (p_m_ref < 1e-4) and (p_mr_adj < 1e-4):
                    mech = 'NONRANDOM_MISS_SURVIVES_TECH_ISOLATED'
                elif (p_m_ref < 1e-3) and (p_mr_adj > 0.01):
                    mech = 'TECH_PLATFORM_DEPTH_CONFOUNDED'
                elif (p_cc > 1e-4) and (p_m_ref > 0.01) and (p_imp < 1e-6):
                    mech = 'IMPUTATION_POWER_OR_LEVERAGE_JUMP'
                else:
                    mech = 'MIXED_OR_MODERATE'

                results.append(dict(
                    suite=suite, trait=tr, marker=r.MARKER, chrom=chrom, pos=int(r.POS),
                    panicle_p=r.MLM_P, panicle_maf=round(r.MAF, 4), panicle_beta=round(r.MLM_Effect, 3),
                    miss_rate=round(float(is_m.mean()), 4),
                    n_ref=n0, n_het=n1, n_alt=n2, n_miss=nm, major_imp=int(maj),
                    y_ref=round(y_ref, 3), y_alt=round(y_alt, 3) if np.isfinite(y_alt) else np.nan, y_miss=round(y_miss, 3),
                    p_reml_imp0=p_imp, p_reml_mean=p_mean, p_reml_cc=p_cc, n_cc=n_cc,
                    beta_imp0=round(b_imp, 3), beta_cc=round(b_cc, 3) if np.isfinite(b_cc) else np.nan,
                    p_miss_all=p_m_all, beta_miss_all=round(b_m_all, 3) if np.isfinite(b_m_all) else np.nan,
                    p_miss_refonly=p_m_ref, beta_miss_refonly=round(b_m_ref, 3) if np.isfinite(b_m_ref) else np.nan,
                    p_miss_adj_tech=p_m_adj, p_miss_ref_adj_tech=p_mr_adj,
                    p_imp0_adj_tech=p_imp_adj, p_joint2df=p_joint2,
                    p_gt_given_miss=p_gt_giv_m, p_miss_given_gt=p_m_giv_gt,
                    ult_frac_miss=round(ult_miss, 3), ult_frac_called=round(ult_called, 3),
                    miss_rate_ult=round(miss_rate_ult, 3), miss_rate_ill_hi20x=round(miss_rate_ill_hi, 3),
                    med_samp_dp_miss=round(dp_miss_samp, 1), med_samp_dp_called=round(dp_call_samp, 1),
                    info_mq=round(info['info_mq'], 1) if np.isfinite(info['info_mq']) else np.nan,
                    info_qd=round(info['info_qd'], 1) if np.isfinite(info['info_qd']) else np.nan,
                    info_exhet=round(info['info_exhet'], 1) if np.isfinite(info['info_exhet']) else np.nan,
                    nb_5kb_n=n_nb, nb_5kb_r05=n_r05, nb_5kb_r07=n_r07, nb_5kb_maxr=max_nb_r,
                    mechanism=mech
                ))
        # Free the 12 GB PANICLE cache before loading the second suite!
        LP._pipes.clear()
        LP._trait.clear()
        gc.collect()

    res_df = pd.DataFrame(results).sort_values(['suite', 'panicle_p'])
    res_df.to_csv(f'{OUT_DIR}/missingness_dissection_loci.tsv', sep='\t', index=False)
    print(f'\nWrote {len(res_df)} dissected loci to {OUT_DIR}/missingness_dissection_loci.tsv')
    print('\n=== Mechanism Summary ===')
    print(res_df.groupby(['suite', 'mechanism']).size())
    print('\n=== Detailed Table ===')
    cols = ['suite', 'trait', 'marker', 'miss_rate', 'n_ref', 'n_alt', 'n_miss',
            'panicle_p', 'p_reml_imp0', 'p_reml_cc', 'p_miss_all', 'p_miss_refonly',
            'p_miss_ref_adj_tech', 'miss_rate_ill_hi20x', 'nb_5kb_r07', 'info_mq', 'mechanism']
    pd.set_option('display.max_columns', 30)
    pd.set_option('display.width', 260)
    pd.set_option('display.max_rows', 100)
    print(res_df[cols].to_string(index=False))

if __name__ == '__main__':
    main()
