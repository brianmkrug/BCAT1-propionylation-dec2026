import os as _os; REPO_ROOT = _os.environ.get("BCAT1_REPO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..", ".."))  # publication: repo-relative root
WORKBOOK = _os.environ.get("BCAT1_ACYLCOA_WORKBOOK") or (REPO_ROOT + "/isotope/Snyder_2026summary.xlsx")  # see DATA_AVAILABILITY.md
import pandas as pd, numpy as np, re
from scipy import stats
F=WORKBOOK
d=pd.read_excel(F,sheet_name='240911',header=None)
h=[str(x) if pd.notna(x) else f'_{i}' for i,x in enumerate(d.iloc[5])]
h[0:6]=['sample','id','line','cond','tracer','rep']
A=d.iloc[6:81].copy(); A.columns=h; A=A[A['id'].notna()].reset_index(drop=True)
A['CoASH']=pd.to_numeric(A['CoASH'],errors='coerce')
def cols(m):
    o=[]
    for c in A.columns:
        cs=str(c)
        if cs==m: o.append((0,c))
        else:
            mm=re.fullmatch(re.escape(m)+r' - 13C(\d+)',cs)
            if mm: o.append((int(mm.group(1)),c))
    return [c for _,c in sorted(o)]
SP=['Acetyl-CoA','3HMG-CoA','Butyryl-CoA','Succinyl-CoA','Malonyl-CoA','Propionyl-CoA','Glutaryl-CoA','3HB-CoA']
for m in SP+['Valeryl-CoA']:
    A[m+'_t']=pd.to_numeric(A[cols(m)].stack(),errors='coerce').groupby(level=0).sum()
A['sumacyl']=A[[m+'_t' for m in SP]].sum(axis=1)
A['totalCoA']=A['sumacyl']+A['CoASH']
K=A[(A.cond.isin(['K27M-HPLM','KO-HPLM']))&(A.tracer=='Isoleucine-C13')].copy()
pd.set_option('display.width',300)

print('=== IS CoASH A FAIR DENOMINATOR?  free CoA as a share of total measured CoA')
K['freefrac']=K.CoASH/K.totalCoA*100
g=K.groupby('cond').freefrac.agg(['mean','std'])
print(g.round(2).to_string())
a=K[K.cond=='K27M-HPLM'].freefrac; b=K[K.cond=='KO-HPLM'].freefrac
print(f'  K27M {a.mean():.2f}%  KO {b.mean():.2f}%   ratio {b.mean()/a.mean():.2f}  Welch p = {stats.ttest_ind(a,b,equal_var=False).pvalue:.4f}')
print('  -> if this differs, CoASH is not a pure loading proxy: it also tracks how acylated the pool is')
print()
print('=== the three candidate denominators, KO / K27M')
for name,col in [('free CoASH','CoASH'),('sum of acyl-CoAs','sumacyl'),('total CoA (free + acyl)','totalCoA')]:
    x=K[K.cond=='K27M-HPLM'][col]; y=K[K.cond=='KO-HPLM'][col]
    print(f'  {name:26s} {y.mean()/x.mean():5.2f}   p = {stats.ttest_ind(x,y,equal_var=False).pvalue:.4f}')
print()
print('=== PROPIONYL-CoA under each normalisation (KO / K27M)')
rows=[]
for name,den in [('raw (no denominator)',None),('÷ free CoASH','CoASH'),('÷ total CoA','totalCoA'),('% of acyl-CoA signal','sumacyl')]:
    for m in SP:
        v=K[m+'_t']/(K[den] if den else 1.0)
        if name.startswith('%'): v=v*100
        x=v[K.cond=='K27M-HPLM']; y=v[K.cond=='KO-HPLM']
        rows.append(dict(norm=name,met=m,K=x.mean(),KO=y.mean(),FC=y.mean()/x.mean(),
                         p=stats.ttest_ind(x,y,equal_var=False).pvalue))
R=pd.DataFrame(rows)
for n,g in R.groupby('norm',sort=False):
    print(f'\n--- {n}')
    print(g[['met','FC','p']].to_string(index=False,float_format=lambda x:f'{x:8.4f}'))
R.to_csv('hplm_denominators.csv',index=False)
