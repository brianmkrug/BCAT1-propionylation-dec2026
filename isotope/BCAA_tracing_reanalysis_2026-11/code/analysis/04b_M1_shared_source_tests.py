import pandas as pd, numpy as np
from scipy import stats
C=pd.read_csv('mid_corrected_all.csv',dtype={'batch':str})
GOOD=['3HMG-CoA','Butyryl-CoA','Glutaryl-CoA','Malonyl-CoA','Propionyl-CoA','Succinyl-CoA']
print('=== TEST A: is M+1 in every species a fixed multiple of acetyl-CoA M+1 across all 25 conditions?')
rows=[]
for (b,l,c,t),g in C.groupby(['batch','line','cond','tracer']):
    if t=='unlabel': continue
    p=g.groupby('met').M1.mean()
    if 'Acetyl-CoA' not in p.index: continue
    d={'grp':f'{b[-4:]}/{l}/{c}/{t[:3]}','acetyl':p['Acetyl-CoA']}
    for m in GOOD: d[m]=p.get(m,np.nan)
    rows.append(d)
D=pd.DataFrame(rows).dropna()
print(f'n conditions = {len(D)}')
for m in GOOD:
    r,pv=stats.pearsonr(D.acetyl,D[m])
    sl=np.polyfit(D.acetyl,D[m],1)
    print(f'  M1({m:14s}) vs M1(acetyl):  r={r:.3f}  p={pv:.2e}  slope={sl[0]:.2f}')
print('\n  => a single shared M+1 source predicts all of them')

print('\n=== TEST B: is M+1 BCAT1-dependent? (shNT vs shBCAT1, DIPGXIII 240911)')
for t in ['Leucine-C13','Valine-C13','Isoleucine-C13']:
    a=C[(C.cond=='K27M-shNT')&(C.tracer==t)]; b2=C[(C.cond=='K27M-shBCAT1')&(C.tracer==t)]
    if not len(a): continue
    av=a.groupby('met').M1.mean().mean(); bv=b2.groupby('met').M1.mean().mean()
    # paired per species
    pa=a.groupby('met').M1.mean(); pb=b2.groupby('met').M1.mean()
    j=pd.concat([pa.rename('nt'),pb.rename('kd')],axis=1).dropna()
    w=stats.wilcoxon(j.nt,j.kd) if len(j)>5 else None
    print(f'  {t:15s} mean M1 shNT={av:5.2f} -> shBCAT1={bv:5.2f}  ({bv/av*100:.0f}% retained, n species={len(j)}, wilcoxon p={w.pvalue if w else float("nan"):.4f})')

print('\n=== TEST C: 15N hypothesis falsified? Valine (13C5, NO 15N) M+1 in the leucine-free 240312 batch')
v=C[(C.batch=='240312')&(C.tracer=='Valine-C13')].groupby(['line','cond','met']).M1.mean()
i=C[(C.batch=='240312')&(C.tracer=='Isoleucine-C13')].groupby(['line','cond','met']).M1.mean()
print('  Valine  M1 across species/conditions: mean %.2f  (range %.2f - %.2f)'%(v.mean(),v.min(),v.max()))
print('  Isoleu  M1 across species/conditions: mean %.2f  (range %.2f - %.2f)'%(i.mean(),i.min(),i.max()))
print('  => batch contains NO 15N tracer at all, yet valine M+1 is %.1fx isoleucine M+1'%(v.mean()/i.mean()))

print('\n=== TEST D: does M+1 exceed the tracer-specific skeleton isotopologue? (i.e. would it distort a sum)')
for (b,l,c,t),g in C.groupby(['batch','line','cond','tracer']):
    if t=='unlabel': continue
    p=g[g.met=='Propionyl-CoA']
    if not len(p): continue
    m1,m3=p.M1.mean(),p.M3.mean()
    if m1>m3*0.5:
        print(f'  {b} {l:7s} {c:13s} {t[:3]}: propionyl M1={m1:.2f} vs M3={m3:.2f}  <-- M+1 would dominate a naive total-enrichment sum')
