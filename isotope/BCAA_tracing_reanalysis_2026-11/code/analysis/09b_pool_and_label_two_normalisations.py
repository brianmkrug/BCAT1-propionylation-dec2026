import os as _os; REPO_ROOT = _os.environ.get("BCAT1_REPO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..", ".."))  # publication: repo-relative root
WORKBOOK = _os.environ.get("BCAT1_ACYLCOA_WORKBOOK") or (REPO_ROOT + "/isotope/Snyder_2026summary.xlsx")  # see DATA_AVAILABILITY.md
import pandas as pd, numpy as np, re
from scipy import stats
F=WORKBOOK
d=pd.read_excel(F,sheet_name='240911',header=None)
h=[str(x) if pd.notna(x) else f'_{i}' for i,x in enumerate(d.iloc[5])]
h[0:8]=['sample','id','line','cond','tracer','rep','prep','n2']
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
SKEL=[('Isoleucine-C13','Valeryl-CoA','M5'),('Isoleucine-C13','Propionyl-CoA','M3'),('Isoleucine-C13','Succinyl-CoA','M3'),('Isoleucine-C13','3HMG-CoA','M2'),
      ('Valine-C13','Butyryl-CoA','M4'),('Valine-C13','Propionyl-CoA','M3'),('Valine-C13','Succinyl-CoA','M3'),
      ('Leucine-C13','Valeryl-CoA','M5'),('Leucine-C13','3HB-CoA','M3'),('Leucine-C13','3HMG-CoA','M2')]
MCOL=[f'M{i}' for i in range(9)]
rows=[]
for t,m,iso in SKEL:
    sub=A[(A.line=='DIPG13')&(A.cond.isin(['K27M-shNT','K27M-shBCAT1']))&(A.tracer==t)].copy()
    sub['total']=pd.to_numeric(sub[cols(m)].stack(),errors='coerce').groupby(level=0).sum()
    sub['perCoA']=sub.total/sub.CoASH
    sub=sub.merge(C[(C.tracer==t)&(C.met==m)][['sample']+MCOL],on='sample',how='left')
    for mode,col in [('raw','total'),('CoASH-normalised','perCoA')]:
        base=sub[sub.cond=='K27M-shNT'][col].mean()
        sub['n']=sub[col]/base
        a=sub[sub.cond=='K27M-shNT']; b=sub[sub.cond=='K27M-shBCAT1']
        f=sub[iso]/100.0; sub['lab']=sub['n']*f
        aL=sub[sub.cond=='K27M-shNT'].lab; bL=sub[sub.cond=='K27M-shBCAT1'].lab
        rows.append(dict(mode=mode,tracer=t[:3],met=m,iso=iso,
            totNT=a['n'].mean(),totNTsem=a['n'].sem(),totKD=b['n'].mean(),totKDsem=b['n'].sem(),
            p_tot=stats.ttest_ind(a['n'],b['n'],equal_var=False).pvalue,
            labNT=aL.mean(),labNTsem=aL.sem(),labKD=bL.mean(),labKDsem=bL.sem(),
            p_lab=stats.ttest_ind(aL,bL,equal_var=False).pvalue,
            fracNT=a[iso].mean(),fracKD=b[iso].mean()))
O=pd.DataFrame(rows); O.to_csv('stacked_both_norm.csv',index=False)
pd.set_option('display.width',300)
for mode,g in O.groupby('mode',sort=False):
    print(f'\n=== {mode}  (shNT total = 1.00)')
    print(g[['tracer','met','iso','totNT','totKD','p_tot','labNT','labKD','p_lab','fracNT','fracKD']].to_string(index=False,float_format=lambda x:f'{x:7.3f}'))
