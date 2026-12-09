# 18_valeryl_denominator_sensitivity.py
# Does including the valeryl (C5) channel in the total-CoA denominator change anything?
# Answer: no — max |delta log2FC| = 0.011, no sign or significance change.
# Needs: shbcat1_abundances.csv (script 16)
import pandas as pd, numpy as np
from scipy import stats
K=pd.read_csv('shbcat1_abundances.csv')
SPEC=['Acetyl-CoA','3HMG-CoA','Succinyl-CoA','Butyryl-CoA','CoASH','Glutaryl-CoA','Malonyl-CoA','Propionyl-CoA','3HB-CoA']
K['tot10']=K.totalCoA+K['Valeryl-CoA']
print('total CoA ratio KD/NT:  9-species %.4f   10-species %.4f'%(
 K[K.cond=='K27M-shBCAT1'].totalCoA.mean()/K[K.cond=='K27M-shNT'].totalCoA.mean(),
 K[K.cond=='K27M-shBCAT1'].tot10.mean()/K[K.cond=='K27M-shNT'].tot10.mean()))
print(f"\n{'species':14s} {'log2FC/9':>9s} {'p':>9s} {'log2FC/10':>10s} {'p':>9s}  {'Δ':>6s}")
for m in SPEC+['Valeryl-CoA']:
    r=[]
    for den in ['totalCoA','tot10']:
        x=K[K.cond=='K27M-shNT'];y=K[K.cond=='K27M-shBCAT1']
        xn=x[m]/x[den]*100; yn=y[m]/y[den]*100
        r.append((np.log2(yn.mean()/xn.mean()),stats.ttest_ind(xn,yn,equal_var=False).pvalue))
    print(f"{m:14s} {r[0][0]:9.3f} {r[0][1]:9.4f} {r[1][0]:10.3f} {r[1][1]:9.4f}  {r[1][0]-r[0][0]:+6.3f}")
# per-tracer propionyl under 10-species
print('\npropionyl per-arm, 10-species denominator:')
for t in ['Isoleucine-C13','Valine-C13','Leucine-C13']:
    s=K[K.tracer==t]; x=s[s.cond=='K27M-shNT'];y=s[s.cond=='K27M-shBCAT1']
    xn=x['Propionyl-CoA']/x.tot10*100; yn=y['Propionyl-CoA']/y.tot10*100
    print(f'  {t[:3]} {np.log2(yn.mean()/xn.mean()):+.3f}  p={stats.ttest_ind(xn,yn,equal_var=False).pvalue:.4f}')
