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
C=pd.read_csv('mid_corrected_all.csv',dtype={'batch':str}); C=C[(C.batch=='240911')&(C.line=='DIPG13')]
def cols(m):
    o=[]
    for c in A.columns:
        cs=str(c)
        if cs==m: o.append((0,c))
        else:
            mm=re.fullmatch(re.escape(m)+r' - 13C(\d+)',cs)
            if mm: o.append((int(mm.group(1)),c))
    return [c for _,c in sorted(o)]
K,O='K27M-HPLM','KO-HPLM'
print('=== loading check in HPLM: free CoASH')
for c in [K,O]:
    v=A[(A.cond==c)&(A.tracer=='Isoleucine-C13')].CoASH
    print(f'   {c:12s} {v.mean():,.0f} ± {v.std():,.0f}')
a=A[(A.cond==K)&(A.tracer=='Isoleucine-C13')].CoASH; b=A[(A.cond==O)&(A.tracer=='Isoleucine-C13')].CoASH
print(f'   KO/K27M = {b.mean()/a.mean():.2f}   Welch p = {stats.ttest_ind(a,b,equal_var=False).pvalue:.4f}')

NODES=[('Valeryl-CoA','M5','C5-acyl-CoA'),('Propionyl-CoA','M3','Propionyl-CoA'),('Succinyl-CoA','M3','Succinyl-CoA'),('3HMG-CoA','M2','HMG-CoA cytosolic')]
MCOL=[f'M{i}' for i in range(9)]
rows=[]
for met,iso,lab in NODES:
    sub=A[(A.cond.isin([K,O]))&(A.tracer=='Isoleucine-C13')].copy()
    sub['total']=pd.to_numeric(sub[cols(met)].stack(),errors='coerce').groupby(level=0).sum()
    sub['perCoA']=sub.total/sub.CoASH
    sub=sub.merge(C[(C.tracer=='Isoleucine-C13')&(C.met==met)][['sample']+MCOL],on='sample',how='left')
    for mode,col in [('raw','total'),('CoASH','perCoA')]:
        base=sub[sub.cond==K][col].mean()
        sub['n']=sub[col]/base
        sub['lab']=sub['n']*sub[iso]/100.0
        x=sub[sub.cond==K]; y=sub[sub.cond==O]
        rows.append(dict(mode=mode,met=met,iso=iso,label=lab,
            totK=x['n'].mean(),totKsem=x['n'].sem(),totO=y['n'].mean(),totOsem=y['n'].sem(),
            p_tot=stats.ttest_ind(x['n'],y['n'],equal_var=False).pvalue,
            labK=x['lab'].mean(),labKsem=x['lab'].sem(),labO=y['lab'].mean(),labOsem=y['lab'].sem(),
            p_lab=stats.ttest_ind(x['lab'],y['lab'],equal_var=False).pvalue,
            fracK=x[iso].mean(),fracKsd=x[iso].std(),fracO=y[iso].mean(),fracOsd=y[iso].std(),
            p_frac=stats.ttest_ind(x[iso],y[iso],equal_var=False).pvalue))
R=pd.DataFrame(rows); R.to_csv('hplm_nodes.csv',index=False)
pd.set_option('display.width',320)
for mode,g in R.groupby('mode',sort=False):
    print(f'\n=== {mode}  (K27M-HPLM total = 1.00)')
    print(g[['label','iso','totK','totKsem','totO','totOsem','p_tot','labK','labO','p_lab','fracK','fracO','p_frac']].to_string(index=False,float_format=lambda x:f'{x:7.4f}'))
