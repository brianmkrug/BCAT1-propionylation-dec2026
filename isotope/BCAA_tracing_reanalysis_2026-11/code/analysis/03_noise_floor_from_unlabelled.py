import pandas as pd, numpy as np
C=pd.read_csv('mid_corrected_all.csv',dtype={'batch':str}); A=pd.read_csv('auc_all.csv')
MC=sorted([c for c in C.columns if c.startswith('M') and c[1:].isdigit()],key=lambda c:int(c[1:]))
pd.set_option('display.width',260)

print('=== A. Species abundance (median total AUC across all samples) — reliability ranking')
ab=A.copy(); ab['tot']=ab[MC].astype(float).sum(axis=1)
r=ab.groupby(['batch','met']).tot.median().unstack(0)

print(r.sort_values(r.columns[-1],ascending=False).to_string(float_format=lambda x:f'{x:,.0f}'))

print('\n=== B. NOISE FLOOR: corrected MID of UNLABELED controls (should be 0 for M1+)')
u=C[C.tracer=='unlabel']
out=[]
for (b,m),g in u.groupby(['batch','met']):
    d={'batch':b,'met':m,'n':len(g)}
    for c in MC[1:6]:
        if g[c].notna().any():
            d[c+'_mean']=g[c].mean(); d[c+'_sd']=g[c].std()
    out.append(d)
N=pd.DataFrame(out)
print(N.to_string(float_format=lambda x:f'{x:6.2f}'))

print('\n=== C. 95% noise ceiling per species = mean + 2*SD of unlabeled, pooled M1..M5')
lim={}
for (b,m),g in u.groupby(['batch','met']):
    vals=[]
    for c in MC[1:]:
        if g[c].notna().any(): vals+=list(g[c].dropna())
    if vals:
        lim[(b,m)]=np.mean(vals)+2*np.std(vals,ddof=1)
        print(f'  {b} {m:16s} noise ceiling = {lim[(b,m)]:.2f} %   (max observed {max(vals):.2f})')
import json; json.dump({f'{k[0]}|{k[1]}':v for k,v in lim.items()},open('noise_ceiling.json','w'))
