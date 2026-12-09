import os as _os; REPO_ROOT = _os.environ.get("BCAT1_REPO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..", ".."))  # publication: repo-relative root
WORKBOOK = _os.environ.get("BCAT1_ACYLCOA_WORKBOOK") or (REPO_ROOT + "/isotope/Snyder_2026summary.xlsx")  # see DATA_AVAILABILITY.md
import pandas as pd, numpy as np
from scipy import stats
F=WORKBOOK
d=pd.read_excel(F,sheet_name='240911',header=None)
h=[str(x) if pd.notna(x) else f'_{i}' for i,x in enumerate(d.iloc[5])]
h[0:8]=['sample','id','line','cond','tracer','rep','prep','n2']
A=d.iloc[6:81].copy(); A.columns=h; A=A[A['id'].notna()].reset_index(drop=True)
import re
def cols(m):
    out=[]
    for c in A.columns:
        cs=str(c)
        if cs==m: out.append((0,c))
        else:
            mm=re.fullmatch(re.escape(m)+r' - 13C(\d+)',cs)
            if mm: out.append((int(mm.group(1)),c))
    return [c for _,c in sorted(out)]
METS=['3HB-CoA','3HMG-CoA','Acetyl-CoA','Butyryl-CoA','Glutaryl-CoA','Malonyl-CoA','Propionyl-CoA','Succinyl-CoA','Valeryl-CoA']
print('CoASH present with data?', 'CoASH' in A.columns, int(pd.to_numeric(A.get('CoASH'),errors='coerce').notna().sum()) if 'CoASH' in A.columns else 0)
rows=[]
for _,r in A.iterrows():
    for m in METS:
        v=pd.to_numeric(r[cols(m)],errors='coerce').fillna(0).values
        rows.append(dict(sample=r['sample'],line=r.line,cond=r.cond,tracer=r.tracer,rep=r.rep,met=m,total=v.sum()))
    rows[-1]['coash']=pd.to_numeric(r.get('CoASH'),errors='coerce')
T=pd.DataFrame(rows)
coash=pd.to_numeric(A['CoASH'],errors='coerce') if 'CoASH' in A.columns else None
T=T.merge(A[['sample']].assign(coash=coash.values),on='sample',suffixes=('','_x'))
T.to_csv('abundance_240911.csv',index=False)

K=T[(T.line=='DIPG13')&(T.cond.isin(['K27M-shNT','K27M-shBCAT1']))]
print('\n=== QC: does total abundance agree across the three tracer groups within a condition?')
print('    (same cells, same condition, only the labelled amino acid differs -> should match)')
for m in ['Propionyl-CoA','Succinyl-CoA','3HMG-CoA','Valeryl-CoA','Butyryl-CoA']:
    s=K[K.met==m]
    g=s.groupby(['cond','tracer']).total.mean().unstack()
    cv=(g.std(axis=1)/g.mean(axis=1)).round(2)
    print(f'  {m:14s} shNT CV across tracers={cv.get("K27M-shNT",np.nan):.2f}  shBCAT1 CV={cv.get("K27M-shBCAT1",np.nan):.2f}')
print('\n=== CoASH (free CoA) as a loading proxy, shNT vs shBCAT1')
c=K[K.met=='Propionyl-CoA'].groupby('cond').coash.agg(['mean','std'])
print(c.to_string())
print('  shBCAT1/shNT =',round(c.loc['K27M-shBCAT1','mean']/c.loc['K27M-shNT','mean'],3))
