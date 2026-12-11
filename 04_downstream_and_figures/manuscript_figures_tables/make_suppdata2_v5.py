#!/usr/bin/env python3
"""Supplementary_Data_2_accessions_phenotypes_PCs_v5.csv = v4 with the seed_{L,a,b}_NE2025_BLUE columns rebuilt from the
Common_Data sorghum v2.4 NE2025 Lab BLUEs (blues_v24/lab; SDSU November 2026 rescans). v4 is read only.
Every changed cell is logged in _v5_CHANGES_cells.tsv (vcf_sample_id, column, old, new, reason)."""
import sys
from pathlib import Path
_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))
from paths import COMMON_DATA_DIR, DATA_DIR  # noqa: E402
import pandas as pd
W=str(DATA_DIR) + '/'
v4=pd.read_csv(W+'Supplementary_Data_2_accessions_phenotypes_PCs_v4.csv',dtype=str,keep_default_na=False)
lab=pd.read_csv(W+'blues_v24/lab/NE2025_seed_Lab_BLUEs.tsv',sep='\t').set_index('genotype')
why='NE2025 Lab BLUEs from Common_Data sorghum v2.4 (SDSU Nov 2026 rescans; blues_v24/lab)'
v5=v4.copy(); log=[]
for t in 'Lab':
    col=f'seed_{t}_NE2025_BLUE'
    new=v5.vcf_sample_id.map(lambda s: '' if s not in lab.index or pd.isna(lab.at[s,f'seed_{t}_NE2025']) else f'{lab.at[s,f"seed_{t}_NE2025"]:.6g}')
    for s,o,n in zip(v5.vcf_sample_id,v5[col],new):
        if o!=n: log.append((s,col,o,n,why))
    v5[col]=new
assert list(v5.columns)==list(v4.columns) and len(v5)==len(v4)
v5.to_csv(W+'Supplementary_Data_2_accessions_phenotypes_PCs_v5.csv',index=False)
L=pd.DataFrame(log,columns=['vcf_sample_id','column','old_value','new_value','reason'])
L.to_csv(W+'Supplementary_Data_2_accessions_phenotypes_PCs_v5_CHANGES_cells.tsv',sep='\t',index=False)
print('changed cells',len(L),'lines',L.vcf_sample_id.nunique(),'newly filled',(L.old_value=='').sum(),'blanked',(L.new_value=='').sum())
for t in 'Lab':
    c=f'seed_{t}_NE2025_BLUE'; print(c,'non-empty v4',(v4[c]!='').sum(),'v5',(v5[c]!='').sum(),'v5 in 916',((v5[c]!='')&(v5.in_v4_916=='1')).sum())
