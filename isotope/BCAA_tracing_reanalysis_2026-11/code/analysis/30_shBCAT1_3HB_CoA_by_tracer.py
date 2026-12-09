# 3HB-CoA abundance, K27M-shNT vs K27M-shBCAT1, separately in each BCAA tracer arm.
# The tracer changes which carbons are labelled, not the pool size, so the three arms are
# three independent well-sets testing the same abundance contrast.
import os as _os; REPO_ROOT = _os.environ.get("BCAT1_REPO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..", ".."))  # publication: repo-relative root
WORKBOOK = _os.environ.get("BCAT1_ACYLCOA_WORKBOOK") or (REPO_ROOT + "/isotope/Snyder_2026summary.xlsx")  # see DATA_AVAILABILITY.md
import pandas as pd, numpy as np, re
from scipy import stats
F=WORKBOOK
d=pd.read_excel(F,sheet_name='240911',header=None)
h=[str(x) if pd.notna(x) else f'_{i}' for i,x in enumerate(d.iloc[5])]
h[0:6]=['sid','sample','line','cond','tracer','rep']
A=d.iloc[6:81].copy(); A.columns=h; A=A[A['sample'].notna()].reset_index(drop=True)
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
SP8=['Acetyl-CoA','3HMG-CoA','Butyryl-CoA','Succinyl-CoA','Malonyl-CoA','Propionyl-CoA','Glutaryl-CoA','3HB-CoA']
for m in SP8+['Valeryl-CoA']:
    A[m+'_t']=pd.to_numeric(A[cols(m)].stack(),errors='coerce').groupby(level=0).sum()
A['tot9']=A[[m+'_t' for m in SP8]].sum(axis=1)+A['CoASH']
A['tot10']=A['tot9']+A['Valeryl-CoA_t']
NT,KD='K27M-shNT','K27M-shBCAT1'
S=A[A.cond.isin([NT,KD])].copy()
print('samples per tracer/cond:', S.groupby(['tracer','cond']).size().to_dict(), '\n')

def contrast(sub,col,den=None):
    v=sub[col]/(sub[den] if den else 1.0)
    x=v[sub.cond==NT]; y=v[sub.cond==KD]
    p=stats.ttest_ind(x,y,equal_var=False).pvalue
    return x.mean(),x.sem(),y.mean(),y.sem(),y.mean()/x.mean(),p

print('=== 3HB-CoA, as % of the nine-channel total CoA pool (the Fig S11 denominator)')
print(f'{"tracer":16s} {"shNT":>14s} {"shBCAT1":>14s} {"KD/NT":>7s} {"Welch p":>9s}')
for tr in ['Leucine-C13','Isoleucine-C13','Valine-C13']:
    sub=S[S.tracer==tr]
    a,ae,b,be,fc,p=contrast(sub,'3HB-CoA_t','tot9')
    print(f'{tr:16s} {a*100:7.3f}±{ae*100:5.3f} {b*100:7.3f}±{be*100:5.3f} {fc:7.2f} {p:9.4f}')
print()
print('=== same, ten-channel denominator (valeryl included)')
for tr in ['Leucine-C13','Isoleucine-C13','Valine-C13']:
    sub=S[S.tracer==tr]
    a,ae,b,be,fc,p=contrast(sub,'3HB-CoA_t','tot10')
    print(f'{tr:16s} {a*100:7.3f}±{ae*100:5.3f} {b*100:7.3f}±{be*100:5.3f} {fc:7.2f} {p:9.4f}')
print()
print('=== same, raw peak area (no denominator)')
for tr in ['Leucine-C13','Isoleucine-C13','Valine-C13']:
    sub=S[S.tracer==tr]
    a,ae,b,be,fc,p=contrast(sub,'3HB-CoA_t')
    print(f'{tr:16s} {a:12.0f} {b:12.0f} {fc:7.2f} {p:9.4f}')
print()
print('=== loading / denominator sanity per tracer arm (KD/NT)')
for tr in ['Leucine-C13','Isoleucine-C13','Valine-C13']:
    sub=S[S.tracer==tr]
    out=[]
    for nm,c in [('CoASH','CoASH'),('tot9','tot9'),('tot10','tot10')]:
        a,_,b,_,fc,p=contrast(sub,c)
        out.append(f'{nm} {fc:.2f}(p{p:.3f})')
    print(f'  {tr:16s} '+'  '.join(out))

print()
print('=== where does 3HB-CoA rank among all species?  (% of nine-channel pool, KD/NT fold change)')
SPECIES=SP8+['CoASH']
rows={}
for sp in SPECIES:
    col=sp if sp=='CoASH' else sp+'_t'
    r=[]
    for tr in ['Leucine-C13','Isoleucine-C13','Valine-C13']:
        sub=S[S.tracer==tr]
        a,_,b,_,fc,p=contrast(sub,col,'tot9')
        r.append((fc,p))
    rows[sp]=r
order=sorted(SPECIES,key=lambda s:np.mean([x[0] for x in rows[s]]))
print(f'{"species":16s} {"Leu":>16s} {"Ile":>16s} {"Val":>16s}   {"mean FC":>8s}')
for sp in order:
    r=rows[sp]
    cells=' '.join(f'{fc:6.2f}(p{p:6.4f})' for fc,p in r)
    print(f'{sp:16s} {cells}   {np.mean([x[0] for x in r]):8.2f}')

print()
print('=== leucine arm: splitting the 3HB-CoA loss into labelled and unlabelled')
sub=S[S.tracer=='Leucine-C13']
import json
mids=pd.read_csv('mid_corrected_all.csv',dtype={'batch':str})
mids=mids[(mids.batch=='240911')&(mids.tracer=='Leucine-C13')&(mids.met=='3HB-CoA')]
m=sub.merge(mids[['sample','M3']].rename(columns={'sample':'sid'}),on='sid',how='left')
assert m['M3'].notna().all(), 'MID join failed'
m['share']=m['3HB-CoA_t']/m['tot9']
base=m[m.cond==NT]['share'].mean()
m['pool']=m['share']/base
m['lab']=m['pool']*m['M3']/100.0
m['unlab']=m['pool']-m['lab']
for k in ['pool','lab','unlab']:
    x=m[m.cond==NT][k]; y=m[m.cond==KD][k]
    print(f'  {k:6s} shNT {x.mean():.4f}±{x.sem():.4f}  shBCAT1 {y.mean():.4f}±{y.sem():.4f}'
          f'  ratio {y.mean()/x.mean():.2f}  p {stats.ttest_ind(x,y,equal_var=False).pvalue:.4f}')

# durable output
out=[]
for sp in SPECIES:
    col=sp if sp=='CoASH' else sp+'_t'
    for tr in ['Leucine-C13','Isoleucine-C13','Valine-C13']:
        sub=S[S.tracer==tr]
        for den,tag in [('tot9','pct_total_CoA_9ch'),(None,'raw_peak_area')]:
            a,ae,b,be,fc,p=contrast(sub,col,den)
            out.append(dict(species=sp,tracer=tr.replace('-C13',''),metric=tag,
                            shNT=a,shNT_sem=ae,shBCAT1=b,shBCAT1_sem=be,fold_KD_NT=fc,welch_p=p))
pd.DataFrame(out).to_csv('shbcat1_3HB_by_tracer.csv',index=False)
print('\nwrote shbcat1_3HB_by_tracer.csv', len(out),'rows')
