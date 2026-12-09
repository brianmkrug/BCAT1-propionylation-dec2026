import pandas as pd, numpy as np
from scipy import stats
C=pd.read_csv('mid_corrected_all.csv',dtype={'batch':str})
K=C[(C.batch=='240911')&(C.line=='DIPG13')&(C.cond.isin(['K27M-shNT','K27M-shBCAT1']))]
def bh(p):
    p=np.asarray(p,float); o=np.argsort(p); q=np.empty_like(p); n=len(p); prev=1
    for i in range(n-1,-1,-1): prev=min(prev,p[o[i]]*n/(i+1)); q[o[i]]=prev
    return q
NODES={'Isoleucine-C13':[('C5-acyl-CoA (2-methylbutyryl)','Valeryl-CoA','M5'),
                         ('Propionyl-CoA','Propionyl-CoA','M3'),
                         ('Succinyl-CoA','Succinyl-CoA','M3'),
                         ('HMG-CoA cytosolic','3HMG-CoA','M2')],
       'Valine-C13':[('C4-acyl-CoA (isobutyryl)','Butyryl-CoA','M4'),
                     ('Propionyl-CoA','Propionyl-CoA','M3'),
                     ('Succinyl-CoA','Succinyl-CoA','M3')],
       'Leucine-C13':[('C5-acyl-CoA (isovaleryl)','Valeryl-CoA','M5'),
                      ('HMG-CoA mitochondrial','3HMG-CoA','M5'),
                      ('3HB-CoA','3HB-CoA','M3'),
                      ('HMG-CoA cytosolic','3HMG-CoA','M2')]}
rows=[]
for t,nodes in NODES.items():
    for lab,met,iso in nodes:
        a=K[(K.cond=='K27M-shNT')&(K.tracer==t)&(K.met==met)][iso].dropna()
        b=K[(K.cond=='K27M-shBCAT1')&(K.tracer==t)&(K.met==met)][iso].dropna()
        if len(a)<3 or len(b)<3: continue
        rows.append(dict(tracer=t[:3],node=lab,iso=iso,shNT=a.mean(),sdNT=a.std(),
                         shKD=b.mean(),sdKD=b.std(),
                         pct=(b.mean()/a.mean()*100) if a.mean()>0 else np.nan,
                         p=stats.ttest_ind(a,b,equal_var=False).pvalue))
R=pd.DataFrame(rows); R['q']=bh(R.p.values)
pd.set_option('display.width',260)
print('=== DIPGXIII shNT vs shBCAT1 — skeleton isotopologues (M+1 excluded)')
print(R.to_string(index=False,float_format=lambda x:f'{x:7.3f}'))
R.to_csv('kd_table.csv',index=False)

print('\n=== conversion ratio succinyl M+3 / propionyl M+3 (isoleucine), per replicate')
for c in ['K27M-shNT','K27M-shBCAT1']:
    s=K[(K.cond==c)&(K.tracer=='Isoleucine-C13')]
    p=s[s.met=='Propionyl-CoA'].set_index('sample').M3; q=s[s.met=='Succinyl-CoA'].set_index('sample').M3
    j=pd.concat([p.rename('p'),q.rename('s')],axis=1).dropna(); r=j.s/j.p
    print(f'  {c:14s} ratio {r.mean():.3f} ± {r.std():.3f}')
a=K[(K.cond=='K27M-shNT')&(K.tracer=='Isoleucine-C13')]
b=K[(K.cond=='K27M-shBCAT1')&(K.tracer=='Isoleucine-C13')]
def rr(s):
    p=s[s.met=='Propionyl-CoA'].set_index('sample').M3; q=s[s.met=='Succinyl-CoA'].set_index('sample').M3
    j=pd.concat([p.rename('p'),q.rename('s')],axis=1).dropna(); return j.s/j.p
print('  Welch p =',round(stats.ttest_ind(rr(a),rr(b),equal_var=False).pvalue,4))

print('\n=== nitrogen readout: mean M+1 across the 7 well-behaved species')
GOOD=['3HMG-CoA','Acetyl-CoA','Butyryl-CoA','Glutaryl-CoA','Malonyl-CoA','Propionyl-CoA','Succinyl-CoA']
for t in ['Isoleucine-C13','Valine-C13','Leucine-C13']:
    a=K[(K.cond=='K27M-shNT')&(K.tracer==t)&(K.met.isin(GOOD))].groupby('met').M1.mean()
    b=K[(K.cond=='K27M-shBCAT1')&(K.tracer==t)&(K.met.isin(GOOD))].groupby('met').M1.mean()
    j=pd.concat([a.rename('nt'),b.rename('kd')],axis=1).dropna()
    w=stats.wilcoxon(j.nt,j.kd)
    print(f'  {t[:3]}  shNT {j.nt.mean():5.2f}%  shBCAT1 {j.kd.mean():5.2f}%  ({j.kd.mean()/j.nt.mean()*100:.0f}% retained, p={w.pvalue:.4f})')
