#!/usr/bin/env python3
"""Characterize structural variation across all 108 sorghum pangenome assemblies
at the 8 high-missingness GWAS loci (7 biological/mixed + 1 technical control).

For each locus (chrom, pos, ref, alt):
  1. Extract BTx623 50-kb reference locus [pos-25kb, pos+25kb], plus left [-25kb,-20kb]
     and right [+20kb,+25kb] 5-kb anchors.
  2. Map left/right anchors to each of the 108 mc_assemblies/chr{c}/*.fa using minimap2.
  3. Extract each assembly's syntenic interval between anchors (up to 500 kb) and align
     it back to the BTx623 50-kb locus with `minimap2 -x asm20 --cs=long -c`.
  4. Measure:
     - syntenic_len & delta_len (vs 50,001 bp BTx623) -> large deletions/insertions/expansions
     - aligned fraction of +-1 kb and +-5 kb windows around lead SNP
     - exact base/state at lead SNP (REF / ALT / OTHER / DELETED / UNALIGNED)
     - largest local indel/SV within +-50 bp, +-500 bp, and +-5 kb of lead SNP
     - local homopolymer run length within +-15 bp of lead SNP in the assembly haplotype
     - multi-copy / repeat hit count of the +-1 kb core sequence in the assembly
"""
import os, sys, re, gzip, subprocess, tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from paths import MINIMAP2_BIN, PANGENOME_DIR

MC_DIR = str(PANGENOME_DIR / 'output' / 'mc_assemblies')
GFF = str(PANGENOME_DIR / 'data' / 'reference.gff3')
MINIMAP2 = MINIMAP2_BIN

LOCI = [
    ('chr8_6444_ctrl',   '8', 64437921, 'C', 'G', 'seed_a_NE2025 (known PAV ctrl)'),
    ('chr9_5769_seedL',  '9', 57685973, 'A', 'G', 'seed_L_NE2025 (p_cc=2.7e-11)'),
    ('chr3_0624_anthr',  '3',  6244381, 'G', 'A', 'anthracnose_aug28 (84.5% Ultima dropout)'),
    ('chr1_7002_Y1flk',  '1', 70021261, 'A', 'G', 'seed_a_NE2025 (82.2% Ultima dropout)'),
    ('chr1_2643_blue',   '1', 26428682, 'G', 'A', 'seed_blue_NE2021 (92 corr SNPs)'),
    ('chr10_0962_seedL', '10', 9622748, 'A', 'C', 'seed_L_NE2025 (20/20 corr SNPs)'),
    ('chr5_7460_seeda',  '5', 74599704, 'A', 'G', 'seed_a_NE2025 (70% miss, 7 corr SNPs)'),
    ('chr7_3480_tech',   '7', 34804382, 'T', 'G', 'seed_length_NE2025 (99.3% Ultima tech ctrl)'),
]

FLANK_HALF = 25000
ANCHOR_LEN = 5000
MAX_SPAN = 400000

def revcomp(s):
    return s.translate(str.maketrans('ACGTNacgtn', 'TGCANtgcan'))[::-1]

def read_single_fasta(path):
    """Read first (or longest) sequence from a single-chromosome FASTA."""
    seqs = {}
    name = None
    chunks = []
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                if name is not None:
                    seqs[name] = ''.join(chunks).upper()
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if name is not None:
            seqs[name] = ''.join(chunks).upper()
    # Return dict of all contigs (usually 1 chromosome)
    return seqs

def max_homopolymer(seq):
    if not seq:
        return 0
    best = cur = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i-1] and seq[i] in 'ACGT':
            cur += 1
            if cur > best:
                best = cur
        else:
            cur = 1
    return best

def parse_cs_at_pos(paf_line, target_pos0, ref_base, alt_base):
    """Walk --cs=long on alignment where query=assembly_locus, target=BTx623_50kb_window.
    Returns dict with exact allele at target_pos0 (0-based within 50kb ref), local indels, and +-1kb/+-5kb stats.
    """
    f = paf_line.rstrip('\n').split('\t')
    qname, qlen, qs, qe, strand = f[0], int(f[1]), int(f[2]), int(f[3]), f[4]
    tname, tlen, ts, te = f[5], int(f[6]), int(f[7]), int(f[8])
    nmatch, alen, mapq = int(f[9]), int(f[10]), int(f[11])
    cs = ''
    for tag in f[12:]:
        if tag.startswith('cs:Z:'):
            cs = tag[5:]
            break
    # Walk cs string relative to target (ref) coordinate starting at ts
    t = ts
    allele = None
    allele_type = None
    indels_50 = []
    indels_500 = []
    indels_5k = []
    subs_50 = 0
    q_context = []  # collect query bases within +-15 bp of target_pos0
    match_1k = 0; aln_1k = 0
    match_5k = 0; aln_5k = 0

    for op, val in re.findall(r'([=:\*\+\-~])([A-Za-z0-9]+)', cs):
        if op == '=':
            L = len(val)
            # Check overlaps with +-1k, +-5k, +-15bp, target_pos0
            o1 = max(0, min(t + L, target_pos0 + 1001) - max(t, target_pos0 - 1000))
            o5 = max(0, min(t + L, target_pos0 + 5001) - max(t, target_pos0 - 5000))
            match_1k += o1; aln_1k += o1
            match_5k += o5; aln_5k += o5
            if t <= target_pos0 < t + L:
                allele = val[target_pos0 - t].upper()
                allele_type = 'MATCH'
            c_lo = max(t, target_pos0 - 15); c_hi = min(t + L, target_pos0 + 16)
            if c_lo < c_hi:
                q_context.append(val[c_lo - t:c_hi - t].upper())
            t += L
        elif op == '*':
            # *<ref><qry>
            rb, qb = val[0].upper(), val[1].upper()
            if abs(t - target_pos0) <= 1000: aln_1k += 1
            if abs(t - target_pos0) <= 5000: aln_5k += 1
            if abs(t - target_pos0) <= 50: subs_50 += 1
            if t == target_pos0:
                allele = qb
                allele_type = 'SUB'
            if abs(t - target_pos0) <= 15:
                q_context.append(qb)
            t += 1
        elif op == '-':
            # deletion from target (ref bases absent in query/assembly)
            L = len(val)
            dist = 0 if (t <= target_pos0 < t + L) else min(abs(t - target_pos0), abs(t + L - 1 - target_pos0))
            if dist <= 50: indels_50.append(-L)
            if dist <= 500: indels_500.append(-L)
            if dist <= 5000: indels_5k.append(-L)
            if t <= target_pos0 < t + L:
                allele = f'DEL({L}bp)'
                allele_type = 'DEL'
            t += L
        elif op == '+':
            # insertion in query (assembly has extra bases)
            L = len(val)
            dist = abs(t - target_pos0)
            if dist <= 50: indels_50.append(L)
            if dist <= 500: indels_500.append(L)
            if dist <= 5000: indels_5k.append(L)
            if dist <= 15:
                q_context.append(val.upper())
        elif op == '~':
            # splice/intron skip (unlikely in asm20)
            m = re.search(r'(\d+)', val)
            if m: t += int(m.group(1))

    qctx_str = ''.join(q_context)
    return dict(
        ts=ts, te=te, qs=qs, qe=qe, strand=strand, mapq=mapq, nmatch=nmatch, alen=alen,
        allele=allele, allele_type=allele_type,
        match_1k=match_1k, aln_1k=aln_1k, match_5k=match_5k, aln_5k=aln_5k,
        subs_50=subs_50,
        max_indel_50=max(indels_50, key=abs) if indels_50 else 0,
        max_indel_500=max(indels_500, key=abs) if indels_500 else 0,
        max_indel_5k=max(indels_5k, key=abs) if indels_5k else 0,
        n_indels_50=len(indels_50),
        q_hp_max15=max_homopolymer(qctx_str),
        q_ctx15=qctx_str[:45],
    )


def analyze_locus(locus_tuple):
    lid, chrom, pos, ref_b, alt_b, desc = locus_tuple
    chr_dir = os.path.join(MC_DIR, f'chr{chrom}')
    btx_path = os.path.join(chr_dir, 'BTx623.fa')
    btx_seqs = read_single_fasta(btx_path)
    # Find chromosome sequence in BTx623.fa
    btx_name, btx_seq = max(btx_seqs.items(), key=lambda kv: len(kv[1]))

    win_s0 = max(0, pos - 1 - FLANK_HALF)
    win_e0 = min(len(btx_seq), pos - 1 + FLANK_HALF + 1)
    ref_win = btx_seq[win_s0:win_e0]
    target_pos0 = (pos - 1) - win_s0
    assert ref_win[target_pos0] == ref_b, f'{lid}: expected {ref_b} at {pos}, got {ref_win[target_pos0]}'

    left_anc = ref_win[:ANCHOR_LEN]
    right_anc = ref_win[-ANCHOR_LEN:]
    core_2kb = ref_win[max(0, target_pos0 - 1000):min(len(ref_win), target_pos0 + 1001)]
    btx_hp15 = max_homopolymer(ref_win[max(0, target_pos0 - 15):min(len(ref_win), target_pos0 + 16)])

    with tempfile.TemporaryDirectory() as td:
        anc_fa = os.path.join(td, 'anchors.fa')
        ref_fa = os.path.join(td, 'ref_50kb.fa')
        with open(anc_fa, 'w') as fh:
            fh.write(f'>LEFT\n{left_anc}\n>RIGHT\n{right_anc}\n>CORE2K\n{core_2kb}\n')
        with open(ref_fa, 'w') as fh:
            fh.write(f'>REF50K\n{ref_win}\n')

        asms = sorted(f[:-3] for f in os.listdir(chr_dir) if f.endswith('.fa'))
        rows = []
        for asm in asms:
            asm_fa = os.path.join(chr_dir, f'{asm}.fa')
            # Map anchors + 2kb core against the assembly chromosome
            paf_anc = subprocess.check_output(
                [MINIMAP2, '-x', 'asm10', '-c', '-N', '5', asm_fa, anc_fa],
                text=True, stderr=subprocess.DEVNULL
            )
            hits = {'LEFT': [], 'RIGHT': [], 'CORE2K': []}
            for line in paf_anc.splitlines():
                f = line.split('\t')
                if f[0] in hits:
                    hits[f[0]].append(dict(
                        qlen=int(f[1]), qs=int(f[2]), qe=int(f[3]), strand=f[4],
                        tname=f[5], tlen=int(f[6]), ts=int(f[7]), te=int(f[8]),
                        nmatch=int(f[9]), alen=int(f[10]), mapq=int(f[11])
                    ))
            # Pick best primary anchor pair on same contig, same strand, reasonable span
            lhits = sorted(hits['LEFT'], key=lambda h: (-h['nmatch'], -h['mapq']))
            rhits = sorted(hits['RIGHT'], key=lambda h: (-h['nmatch'], -h['mapq']))
            core_n_hits = sum(1 for h in hits['CORE2K'] if h['alen'] >= 500 and h['nmatch'] / max(1, h['alen']) >= 0.80)
            core_best_cov = max((h['qe'] - h['qs']) / h['qlen'] for h in hits['CORE2K']) if hits['CORE2K'] else 0.0

            best_pair = None
            for lh in lhits[:5]:
                for rh in rhits[:5]:
                    if lh['tname'] != rh['tname'] or lh['strand'] != rh['strand']:
                        continue
                    s_pos = min(lh['ts'], rh['ts'])
                    e_pos = max(lh['te'], rh['te'])
                    span = e_pos - s_pos
                    if 1000 <= span <= MAX_SPAN:
                        score = lh['nmatch'] + rh['nmatch']
                        if best_pair is None or score > best_pair[0]:
                            best_pair = (score, lh, rh, s_pos, e_pos, span)

            row = dict(
                locus=lid, chrom=chrom, pos=pos, ref=ref_b, alt=alt_b, btx_hp15=btx_hp15,
                assembly=asm, anchor_ok=best_pair is not None,
                syntenic_span=np.nan, delta_span=np.nan, span_has_N=0,
                core2k_hits=core_n_hits, core2k_best_cov=round(core_best_cov, 3),
                snp_state='NO_ANCHOR', snp_base='',
                cov_1kb=0.0, id_1kb=np.nan, cov_5kb=0.0, id_5kb=np.nan,
                subs_50bp=np.nan, max_indel_50bp=0, max_indel_500bp=0, max_indel_5kb=0,
                asm_hp15=np.nan, asm_ctx15='', mapq=np.nan, n_aln_segs=0
            )

            if best_pair is not None:
                _, lh, rh, s_pos, e_pos, span = best_pair
                asm_seqs = read_single_fasta(asm_fa)
                subseq = asm_seqs[lh['tname']][s_pos:e_pos]
                if lh['strand'] == '-':
                    subseq = revcomp(subseq)
                n_cnt = subseq.count('N')
                row['syntenic_span'] = span
                row['delta_span'] = span - len(ref_win)
                row['span_has_N'] = n_cnt

                qry_fa = os.path.join(td, 'qry.fa')
                with open(qry_fa, 'w') as fh:
                    fh.write(f'>{asm}\n{subseq}\n')
                paf_loc = subprocess.check_output(
                    [MINIMAP2, '-x', 'asm20', '--cs=long', '-c', '--secondary=no', ref_fa, qry_fa],
                    text=True, stderr=subprocess.DEVNULL
                )
                lines = [l for l in paf_loc.splitlines() if l.strip()]
                row['n_aln_segs'] = len(lines)
                # Aggregate +-1kb and +-5kb coverage across non-overlapping aligned segments + find segment covering target_pos0
                cov1 = np.zeros(2001, dtype=bool)
                cov5 = np.zeros(10001, dtype=bool)
                m1_tot = a1_tot = m5_tot = a5_tot = 0
                snp_hit = None
                for l in lines:
                    info = parse_cs_at_pos(l, target_pos0, ref_b, alt_b)
                    # mark covered target coords in +-1k and +-5k
                    s1 = max(0, info['ts'] - (target_pos0 - 1000)); e1 = min(2001, info['te'] - (target_pos0 - 1000))
                    if s1 < e1: cov1[s1:e1] = True
                    s5 = max(0, info['ts'] - (target_pos0 - 5000)); e5 = min(10001, info['te'] - (target_pos0 - 5000))
                    if s5 < e5: cov5[s5:e5] = True
                    m1_tot += info['match_1k']; a1_tot += info['aln_1k']
                    m5_tot += info['match_5k']; a5_tot += info['aln_5k']
                    if info['ts'] <= target_pos0 < info['te']:
                        if snp_hit is None or info['nmatch'] > snp_hit['nmatch']:
                            snp_hit = info

                row['cov_1kb'] = round(float(cov1.mean()), 3)
                row['cov_5kb'] = round(float(cov5.mean()), 3)
                row['id_1kb'] = round(m1_tot / a1_tot, 4) if a1_tot > 0 else np.nan
                row['id_5kb'] = round(m5_tot / a5_tot, 4) if a5_tot > 0 else np.nan

                if snp_hit is not None:
                    al = snp_hit['allele']
                    row['snp_base'] = al or ''
                    row['mapq'] = snp_hit['mapq']
                    row['subs_50bp'] = snp_hit['subs_50']
                    row['max_indel_50bp'] = snp_hit['max_indel_50']
                    row['max_indel_500bp'] = snp_hit['max_indel_500']
                    row['max_indel_5kb'] = snp_hit['max_indel_5k']
                    row['asm_hp15'] = snp_hit['q_hp_max15']
                    row['asm_ctx15'] = snp_hit['q_ctx15']
                    if snp_hit['allele_type'] == 'DEL':
                        row['snp_state'] = 'DELETED_BASE'
                    elif al == ref_b:
                        row['snp_state'] = 'REF'
                    elif al == alt_b:
                        row['snp_state'] = 'ALT'
                    else:
                        row['snp_state'] = 'OTHER_BASE'
                else:
                    # Lead SNP not aligned inside the syntenic interval!
                    if row['delta_span'] <= -500:
                        row['snp_state'] = 'ABSENT_DELETION'
                    elif row['cov_1kb'] < 0.20:
                        row['snp_state'] = 'ABSENT_OR_DIVERGED_REPLACEMENT'
                    else:
                        row['snp_state'] = 'LOCAL_UNALIGNED_BREAK'
            rows.append(row)
    return lid, rows


def extract_nearby_genes():
    """Extract BTx623 v5.1 genes within +-25 kb of each locus."""
    genes = []
    if not os.path.exists(GFF):
        return pd.DataFrame()
    with open(GFF) as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) < 9 or f[2] != 'gene':
                continue
            c = f[0].replace('Chr0', '').replace('Chr', '').replace('chr0', '').replace('chr', '').lstrip('0')
            s, e, strand = int(f[3]), int(f[4]), f[6]
            m = re.search(r'ID=([^;]+)', f[8])
            gid = m.group(1) if m else ''
            for lid, lc, lpos, *_ in LOCI:
                if c == lc and e >= lpos - 25000 and s <= lpos + 25000:
                    dist = 0 if (s <= lpos <= e) else min(abs(s - lpos), abs(e - lpos))
                    genes.append(dict(locus=lid, chrom=lc, lead_pos=lpos, gene_id=gid, start=s, end=e, strand=strand, dist_bp=dist))
    return pd.DataFrame(genes)


def main():
    out_dir = sys.argv[1]
    os.makedirs(out_dir, exist_ok=True)
    all_rows = []
    with ProcessPoolExecutor(max_workers=8) as ex:
        for lid, rows in ex.map(analyze_locus, LOCI):
            print(f'Finished {lid}: {len(rows)} assemblies', flush=True)
            all_rows.extend(rows)
    df = pd.DataFrame(all_rows)
    df.to_csv(os.path.join(out_dir, 'pangenome_108asm_sv_calls.tsv'), sep='\t', index=False)

    gdf = extract_nearby_genes()
    gdf.to_csv(os.path.join(out_dir, 'pangenome_nearby_genes.tsv'), sep='\t', index=False)

    # Print crisp per-locus summary
    print('\n=== 108-ASSEMBLY PANGENOME SV SUMMARY ===')
    for lid, chrom, pos, ref_b, alt_b, desc in LOCI:
        sub = df[df['locus'] == lid]
        st = sub['snp_state'].value_counts().to_dict()
        dspan = sub['delta_span'].dropna()
        print(f'\n[{lid}] chr{chrom}:{pos} {ref_b}>{alt_b} | {desc}')
        print(f'  States (n={len(sub)}): {st}')
        print(f'  Syntenic delta_span (bp vs 50kb BTx623): min={dspan.min():.0f}, p10={dspan.quantile(0.1):.0f}, med={dspan.median():.0f}, p90={dspan.quantile(0.9):.0f}, max={dspan.max():.0f}')
        print(f'  cov_1kb < 0.50: {(sub.cov_1kb < 0.50).sum()}/108 | cov_5kb < 0.50: {(sub.cov_5kb < 0.50).sum()}/108 | core2k_hits >= 2: {(sub.core2k_hits >= 2).sum()}/108')
        for state in ['REF', 'ALT']:
            ss = sub[sub['snp_state'] == state]
            if len(ss):
                print(f'  Within {state} (n={len(ss)}): med_delta_span={ss.delta_span.median():.0f}bp, med_cov1k={ss.cov_1kb.median():.3f}, med_id1k={ss.id_1kb.median():.4f}, med_subs50={ss.subs_50bp.median():.1f}, med_max_indel50={ss.max_indel_50bp.median():.0f}bp, med_max_indel500={ss.max_indel_500bp.median():.0f}bp, med_hp15={ss.asm_hp15.median():.1f} (BTx={sub.btx_hp15.iloc[0]})')

if __name__ == '__main__':
    main()
