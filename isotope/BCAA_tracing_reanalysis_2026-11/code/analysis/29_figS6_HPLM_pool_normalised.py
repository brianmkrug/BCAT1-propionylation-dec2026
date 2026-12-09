# Fig S6 (revised): isoleucine branch in HPLM, K27M vs KO, pool normalised to the TOTAL CoA POOL.
# Emits both the ten-channel denominator (valeryl included; the figure of record, because the
# C5 channel is 11.3% vs 34.3% of the pool between the two arms) and the nine-channel one.
import os as _os; REPO_ROOT = _os.environ.get("BCAT1_REPO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..", ".."))  # publication: repo-relative root
WORKBOOK = _os.environ.get("BCAT1_ACYLCOA_WORKBOOK") or (REPO_ROOT + "/isotope/Snyder_2026summary.xlsx")  # see DATA_AVAILABILITY.md
import pandas as pd, numpy as np, re, json
from scipy import stats
F=WORKBOOK
d=pd.read_excel(F,sheet_name='240911',header=None)
h=[str(x) if pd.notna(x) else f'_{i}' for i,x in enumerate(d.iloc[5])]
h[0:6]=['sample','id','line','cond','tracer','rep']
A=d.iloc[6:81].copy(); A.columns=h; A=A[A['id'].notna()].reset_index(drop=True)
A['CoASH']=pd.to_numeric(A['CoASH'],errors='coerce')
C=pd.read_csv('mid_corrected_all.csv',dtype={'batch':str}); C=C[(C.batch=='240911')&(C.line=='DIPG13')]
NC=json.load(open('noise_ceiling.json'))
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
K,O='K27M-HPLM','KO-HPLM'
MC=[f'M{i}' for i in range(9)]
NODES=[('Valeryl-CoA','M5','C5-acyl-CoA','M+5  2-methylbutyryl','ACAT1',False),
       ('Propionyl-CoA','M3','Propionyl-CoA','M+3','PCC · MMUT',False),
       ('Succinyl-CoA','M3','Succinyl-CoA','M+3','ACLY · HMGCS1',True),
       ('3HMG-CoA','M2','HMG-CoA cytosolic','M+2',None,False)]

def build(den):
    recs=[]
    for met,iso,lab,sub,enz,dash in NODES:
        s=A[(A.cond.isin([K,O]))&(A.tracer=='Isoleucine-C13')].copy()
        s['val']=s[met+'_t']/s[den]
        s=s.merge(C[(C.tracer=='Isoleucine-C13')&(C.met==met)][['sample']+MC],on='sample',how='left')
        assert s[iso].notna().all(), f'missing MID for {met}'
        base=s[s.cond==K]['val'].mean()
        s['n']=s['val']/base
        s['lab']=s['n']*s[iso]/100.0
        x=s[s.cond==K]; y=s[s.cond==O]
        recs.append(dict(met=met,iso=iso,label=lab,sub=sub,enz=enz,dash=dash,
            totK=x['n'].mean(),totKsem=x['n'].sem(),totKpts=list(x['n']),
            totO=y['n'].mean(),totOsem=y['n'].sem(),totOpts=list(y['n']),
            p_tot=stats.ttest_ind(x['n'],y['n'],equal_var=False).pvalue,
            labK=x['lab'].mean(),labO=y['lab'].mean(),
            p_lab=stats.ttest_ind(x['lab'],y['lab'],equal_var=False).pvalue,
            fracK=x[iso].mean(),fracO=y[iso].mean(),
            p_frac=stats.ttest_ind(x[iso],y[iso],equal_var=False).pvalue,
            ceiling=NC.get('240911|'+met)))
    return recs

out={'ten':build('tot10'),'nine':build('tot9')}
S=A[(A.cond.isin([K,O]))&(A.tracer=='Isoleucine-C13')]
out['meta']=dict(nK=int((S.cond==K).sum()),nO=int((S.cond==O).sum()),
  valeryl_share_K=float((S[S.cond==K]['Valeryl-CoA_t']/S[S.cond==K]['tot10']).mean()*100),
  valeryl_share_O=float((S[S.cond==O]['Valeryl-CoA_t']/S[S.cond==O]['tot10']).mean()*100),
  coash_share_K=float((S[S.cond==K]['CoASH']/S[S.cond==K]['tot9']).mean()*100),
  coash_share_O=float((S[S.cond==O]['CoASH']/S[S.cond==O]['tot9']).mean()*100),
  coash_share_p=float(stats.ttest_ind(S[S.cond==K]['CoASH']/S[S.cond==K]['tot9'],
                                      S[S.cond==O]['CoASH']/S[S.cond==O]['tot9'],equal_var=False).pvalue))
json.dump(out,open('figS6_nodes.json','w'),indent=1)
for mode in ('ten','nine'):
    print(f'--- {mode}-channel total CoA  (K27M = 1.00)')
    for r in out[mode]:
        print(f"  {r['label']:20s} K {r['totK']:.2f}±{r['totKsem']:.2f}  KO {r['totO']:.2f}±{r['totOsem']:.2f}"
              f"  p_pool {r['p_tot']:.4f}   enr {r['fracK']:6.2f} vs {r['fracO']:6.2f}  p_frac {r['p_frac']:.4g}"
              f"   ceiling {r['ceiling']}")
print('meta',json.dumps(out['meta'],indent=1))
