import pandas as pd, numpy as np
from scipy import stats
C=pd.read_csv('mid_corrected_all.csv',dtype={'batch':str})
def W(a,b):
    if len(a)<3 or len(b)<3: return np.nan
    return stats.ttest_ind(a,b,equal_var=False).pvalue
def bh(p):
    p=np.asarray(p,float); ok=~np.isnan(p); q=np.full_like(p,np.nan)
    pp=p[ok]; o=np.argsort(pp); n=len(pp); prev=1; qq=np.empty(n)
    for i in range(n-1,-1,-1):
        prev=min(prev,pp[o[i]]*n/(i+1)); qq[o[i]]=prev
    q[ok]=qq; return q

PAIRS=[('240312','BT245','K27M','KO','BT245 (batch 1)'),
       ('240312','DIPG13','K27M','KO','DIPGXIII (batch 1)'),
       ('240911','DIPG13','K27M-DM','KO-DM','DIPGXIII DMEM (batch 2)'),
       ('240911','DIPG13','K27M-HPLM','KO-HPLM','DIPGXIII HPLM (batch 2)'),
       ('240911','BT245','K27M','KO','BT245 (batch 2)'),
       ('240911','DIPG13','K27M','KO','DIPGXIII (batch 2)')]
SPEC={'Isoleucine-C13':[('Valeryl-CoA','M5'),('Propionyl-CoA','M3'),('Succinyl-CoA','M3'),('3HMG-CoA','M2'),('Acetyl-CoA','M2')],
      'Valine-C13':[('Butyryl-CoA','M4'),('Propionyl-CoA','M3'),('Succinyl-CoA','M3')],
      'Leucine-C13':[('Valeryl-CoA','M5'),('3HMG-CoA','M5'),('3HMG-CoA','M2'),('Acetyl-CoA','M2'),('3HB-CoA','M3'),('Succinyl-CoA','M3')]}
rows=[]
for t,specs in SPEC.items():
    for b,l,cK,cO,lab in PAIRS:
        for m,iso in specs:
            k=C[(C.batch==b)&(C.line==l)&(C.cond==cK)&(C.tracer==t)&(C.met==m)][iso].dropna()
            o=C[(C.batch==b)&(C.line==l)&(C.cond==cO)&(C.tracer==t)&(C.met==m)][iso].dropna()
            if len(k)<3 or len(o)<3: continue
            rows.append(dict(tracer=t[:3],ctx=lab,met=m,iso=iso,K27M=k.mean(),sdK=k.std(),KO=o.mean(),sdO=o.std(),
                             FC=k.mean()/max(o.mean(),1e-9),p=W(k,o)))
R=pd.DataFrame(rows); R['q']=bh(R.p.values)
pd.set_option('display.width',300)
print('=== FIGURE-READY: K27M vs KO, skeleton isotopologues only (M+1 excluded)')
for t,g in R.groupby('tracer'):
    print(f'\n--- {t}')
    print(g[['ctx','met','iso','K27M','sdK','KO','sdO','FC','p','q']].to_string(index=False,float_format=lambda x:f'{x:7.3f}'))
R.to_csv('figure_table.csv',index=False)
