import pandas as pd, numpy as np
from scipy import stats
C=pd.read_csv('mid_corrected_all.csv',dtype={'batch':str})
GOOD=['3HMG-CoA','Acetyl-CoA','Butyryl-CoA','Glutaryl-CoA','Malonyl-CoA','Propionyl-CoA','Succinyl-CoA']
C=C[C.met.isin(GOOD)]
N15={'Leucine-C13':'13C6 + 15N','Valine-C13':'13C5 + 15N','Isoleucine-C13':'13C6 only','unlabel':'none'}
print('=== M+1 vs tracer 15N content  (every condition, both batches)')
rows=[]
for (b,l,c,t),g in C.groupby(['batch','line','cond','tracer']):
    v=g.groupby('met').M1.mean()
    rows.append(dict(batch=b,line=l,cond=c,tracer=t,lab=N15[t],m1=v.mean(),lo=v.min(),hi=v.max()))
R=pd.DataFrame(rows)
for lab,g in R.groupby('lab'):
    print(f'  {lab:12s}  n={len(g):2d} conditions   mean M+1 = {g.m1.mean():5.2f}%   range {g.lo.min():.2f} - {g.hi.max():.2f}')
a=R[R.lab.str.contains('15N')].m1; b2=R[R.lab=='13C6 only'].m1; c2=R[R.lab=='none'].m1
print(f'\n  15N-containing tracers vs 13C-only:  {a.mean():.2f}% vs {b2.mean():.2f}%   Welch p = {stats.ttest_ind(a,b2,equal_var=False).pvalue:.2e}')
print(f'  13C-only tracer vs unlabelled controls: {b2.mean():.2f}% vs {c2.mean():.2f}%   Welch p = {stats.ttest_ind(b2,c2,equal_var=False).pvalue:.3f}  <- indistinguishable')
print('\n  separation: every 15N condition exceeds every 13C-only condition?',
      a.min()>b2.max(), f'(min 15N={a.min():.2f}, max 13C-only={b2.max():.2f})')

print('\n=== Is the per-species M+1 ratio CONSTANT across conditions? (expected if one shared CoA-borne label)')
piv=C[C.tracer!='unlabel'].groupby(['batch','line','cond','tracer','met']).M1.mean().unstack()
piv=piv.div(piv['Acetyl-CoA'],axis=0).drop(columns=['Acetyl-CoA'])
piv=piv[piv.notna().all(axis=1)]
print('  ratio to acetyl-CoA M+1, mean ± SD across', len(piv), 'conditions:')
for c in piv.columns:
    print(f'    {c:14s} {piv[c].mean():.2f} ± {piv[c].std():.2f}   (CV {piv[c].std()/piv[c].mean():.2f})')

print('\n=== BCAT1-dependence = nitrogen transfer, as expected if M+1 is 15N')
print('  (BCAT1 moves the amino N from the BCAA onto alpha-KG -> glutamate -> serine -> cysteine -> CoA cysteamine)')
for t in ['Leucine-C13','Valine-C13','Isoleucine-C13']:
    nt=C[(C.cond=='K27M-shNT')&(C.tracer==t)].groupby('met').M1.mean()
    kd=C[(C.cond=='K27M-shBCAT1')&(C.tracer==t)].groupby('met').M1.mean()
    j=pd.concat([nt.rename('nt'),kd.rename('kd')],axis=1).dropna()
    if not len(j): continue
    w=stats.wilcoxon(j.nt,j.kd)
    print(f'  {N15[t]:12s} {t[:3]}  shNT {j.nt.mean():5.2f}% -> shBCAT1 {j.kd.mean():5.2f}%   ({(1-j.kd.mean()/j.nt.mean())*100:.0f}% loss, p={w.pvalue:.4f})')
print('\n  mass difference 13C1 vs 15N1 = %.5f Da = %.2f mDa'%(1.003355-0.997035,(1.003355-0.997035)*1000))
