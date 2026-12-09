import pandas as pd, numpy as np
from scipy import stats
C=pd.read_csv('mid_corrected_all.csv',dtype={'batch':str})
def g(b,l,c,t,m,iso):
    v=C[(C.batch==b)&(C.line==l)&(C.cond==c)&(C.tracer==t)&(C.met==m)][iso].dropna()
    return (v.mean(),v.std(),len(v)) if len(v) else (np.nan,np.nan,0)
NODES={
 'Ile':[('240312','C5-acyl-CoA (2-methylbutyryl)','Valeryl-CoA','M5'),
        ('240312','Propionyl-CoA','Propionyl-CoA','M3'),
        ('240312','Succinyl-CoA','Succinyl-CoA','M3'),
        ('240312','HMG-CoA cytosolic','3HMG-CoA','M2'),
        ('240312','Acetyl-CoA','Acetyl-CoA','M2')],
 'Val':[('240312','C4-acyl-CoA (isobutyryl)','Butyryl-CoA','M4'),
        ('240312','Propionyl-CoA','Propionyl-CoA','M3'),
        ('240312','Succinyl-CoA','Succinyl-CoA','M3')],
 'Leu':[('240911','C5-acyl-CoA (isovaleryl)','Valeryl-CoA','M5'),
        ('240911','HMG-CoA mitochondrial','3HMG-CoA','M5'),
        ('240911','HMG-CoA cytosolic','3HMG-CoA','M2'),
        ('240911','3HB-CoA','3HB-CoA','M3'),
        ('240911','Acetyl-CoA','Acetyl-CoA','M2')]}
TR={'Ile':'Isoleucine-C13','Val':'Valine-C13','Leu':'Leucine-C13'}
for line in ['DIPG13','BT245']:
    print(f'\n################ {line} ################')
    for br,nodes in NODES.items():
        print(f'-- {br} branch')
        for b,label,met,iso in nodes:
            kc,koc=('K27M','KO')
            mk,sk,nk=g(b,line,kc,TR[br],met,iso); mo,so,no=g(b,line,koc,TR[br],met,iso)
            if nk==0: continue
            p=stats.ttest_ind(C[(C.batch==b)&(C.line==line)&(C.cond==kc)&(C.tracer==TR[br])&(C.met==met)][iso].dropna(),
                              C[(C.batch==b)&(C.line==line)&(C.cond==koc)&(C.tracer==TR[br])&(C.met==met)][iso].dropna(),
                              equal_var=False).pvalue if no>2 else np.nan
            print(f'   {label:32s} {iso}  K27M {mk:6.2f}±{sk:4.2f}   KO {mo:6.2f}±{so:4.2f}   p={p:.4f}' if no>2 else
                  f'   {label:32s} {iso}  K27M {mk:6.2f}±{sk:4.2f}   KO   n/a')
