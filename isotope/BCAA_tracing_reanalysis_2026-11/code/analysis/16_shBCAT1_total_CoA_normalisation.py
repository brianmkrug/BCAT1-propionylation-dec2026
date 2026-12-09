# 16_shBCAT1_total_CoA_normalisation.py
# DIPGXIII K27M shNT vs shBCAT1, batch 240911.
# Establishes the loading problem, tests whether free CoASH is a fair denominator here,
# and expresses every species as a share of total CoA (free CoASH + all nine acyl-CoAs).
# Outputs: shbcat1_abundances.csv, shbcat1_composition.csv, shbcat1_bars.json, figS10.json
import os as _os; REPO_ROOT = _os.environ.get("BCAT1_REPO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..", ".."))  # publication: repo-relative root
WORKBOOK = _os.environ.get("BCAT1_ACYLCOA_WORKBOOK") or (REPO_ROOT + "/isotope/Snyder_2026summary.xlsx")  # see DATA_AVAILABILITY.md
import pandas as pd, numpy as np, re, json
from scipy import stats
F=WORKBOOK
d=pd.read_excel(F,sheet_name='240911',header=None)
hS=[str(x) for x in d.iloc[161]]; S=d.iloc[162:237].reset_index(drop=True)
hA=[str(x) for x in d.iloc[5]];  A=d.iloc[6:81].reset_index(drop=True)
SPEC=['Acetyl-CoA','3HMG-CoA','Succinyl-CoA','Butyryl-CoA','CoASH','Glutaryl-CoA','Malonyl-CoA','Propionyl-CoA','3HB-CoA']
ACYL=[s for s in SPEC if s!='CoASH']
X=pd.DataFrame({'sid':pd.to_numeric(A[0],errors='coerce').values,'sample':A[1].values,'line':A[2].values,'cond':A[3].values,'tracer':A[4].values})
for m in SPEC+['Valeryl-CoA']:
    i=[j for j,c in enumerate(hS) if c==m]
    X[m]=pd.to_numeric(S[i[0]],errors='coerce').values
X['totalCoA']=X[ACYL].sum(axis=1)+X['CoASH']
K=X[(X.line=='DIPG13')&(X.cond.isin(['K27M-shNT','K27M-shBCAT1']))].copy()
K.to_csv('shbcat1_abundances.csv',index=False)
print('=== LOADING: shBCAT1 / shNT')
for t in ['Isoleucine-C13','Valine-C13','Leucine-C13']:
    a=K[(K.cond=='K27M-shNT')&(K.tracer==t)]; b=K[(K.cond=='K27M-shBCAT1')&(K.tracer==t)]
    print(f'  {t[:3]}  CoASH {b.CoASH.mean()/a.CoASH.mean():.3f} (p={stats.ttest_ind(a.CoASH,b.CoASH,equal_var=False).pvalue:.4f})   totalCoA {b.totalCoA.mean()/a.totalCoA.mean():.3f} (p={stats.ttest_ind(a.totalCoA,b.totalCoA,equal_var=False).pvalue:.4f})')
a=K[K.cond=='K27M-shNT']; b=K[K.cond=='K27M-shBCAT1']
print(f'  POOLED (n=15 v 15) CoASH {b.CoASH.mean()/a.CoASH.mean():.3f}   totalCoA {b.totalCoA.mean()/a.totalCoA.mean():.3f} (p={stats.ttest_ind(a.totalCoA,b.totalCoA,equal_var=False).pvalue:.2e})')
print()
print('=== free CoASH as % of total CoA — is the denominator fair here?')
K['freefrac']=K.CoASH/K.totalCoA*100
for t in ['Isoleucine-C13','Valine-C13','Leucine-C13']:
    a=K[(K.cond=='K27M-shNT')&(K.tracer==t)].freefrac; b=K[(K.cond=='K27M-shBCAT1')&(K.tracer==t)].freefrac
    print(f'  {t[:3]}  shNT {a.mean():.2f}%  shBCAT1 {b.mean():.2f}%  p={stats.ttest_ind(a,b,equal_var=False).pvalue:.4f}')
aa=K[K.cond=='K27M-shNT'].freefrac; bb=K[K.cond=='K27M-shBCAT1'].freefrac
print(f'  POOLED shNT {aa.mean():.2f}%  shBCAT1 {bb.mean():.2f}%  p={stats.ttest_ind(aa,bb,equal_var=False).pvalue:.4f}')
print()
rows=[]
for scope,sub in [('pooled',K)]+[(t[:3],K[K.tracer==t]) for t in ['Isoleucine-C13','Valine-C13','Leucine-C13']]:
    x=sub[sub.cond=='K27M-shNT']; y=sub[sub.cond=='K27M-shBCAT1']
    for m in SPEC:
        xn=x[m]/x.totalCoA*100; yn=y[m]/y.totalCoA*100
        rows.append(dict(scope=scope,met=m,nx=len(x),ny=len(y),
            rawNT=x[m].mean(),rawKD=y[m].mean(),raw_log2FC=np.log2(y[m].mean()/x[m].mean()),
            raw_p=stats.ttest_ind(x[m],y[m],equal_var=False).pvalue,
            nrmNT=xn.mean(),nrmNTsem=xn.sem(),nrmKD=yn.mean(),nrmKDsem=yn.sem(),
            nrm_log2FC=np.log2(yn.mean()/xn.mean()),
            nrm_p=stats.ttest_ind(xn,yn,equal_var=False).pvalue,
            nrmNTpts=list(xn.values),nrmKDpts=list(yn.values)))
R=pd.DataFrame(rows)
pd.set_option('display.width',320)
print('=== COMPOSITION, shNT vs shBCAT1 (log2FC = shBCAT1 / shNT)')
print(R[R.scope=='pooled'][['met','nx','ny','rawNT','rawKD','raw_log2FC','raw_p','nrmNT','nrmKD','nrm_log2FC','nrm_p']].sort_values('nrm_log2FC').to_string(index=False,float_format=lambda x:f'{x:11.4f}'))
print()
print('=== per-tracer consistency of the normalised log2FC')
p=R[R.scope!='pooled'].pivot_table(index='met',columns='scope',values='nrm_log2FC')
p['pooled']=R[R.scope=='pooled'].set_index('met').nrm_log2FC
print(p.round(3).to_string())
R.drop(columns=['nrmNTpts','nrmKDpts']).to_csv('shbcat1_composition.csv',index=False)
json.dump(rows,open('shbcat1_bars.json','w'),default=float)

# ---- figure payload for Fig S10: loading panels + per-tracer consistency -------------
import json as _json
TRm={'Isoleucine-C13':'Iso','Valine-C13':'Val','Leucine-C13':'Leu'}
K['tr']=K.tracer.map(TRm); K['cshare']=K.CoASH/K.totalCoA*100
fig={'load':[],'pertracer':[]}
for sc in ['pooled','Iso','Val','Leu']:
    s=K if sc=='pooled' else K[K.tr==sc]
    a=s[s.cond=='K27M-shNT'].totalCoA.values/1e6; b=s[s.cond=='K27M-shBCAT1'].totalCoA.values/1e6
    ca=s[s.cond=='K27M-shNT'].cshare.values;      cb=s[s.cond=='K27M-shBCAT1'].cshare.values
    fig['load'].append(dict(scope=sc,n=len(a),
        tNT=a.mean(),tNTsem=a.std(ddof=1)/len(a)**.5,tKD=b.mean(),tKDsem=b.std(ddof=1)/len(b)**.5,
        tNTpts=a.tolist(),tKDpts=b.tolist(),tratio=b.mean()/a.mean(),
        tp=float(stats.ttest_ind(a,b,equal_var=False).pvalue),
        cNT=ca.mean(),cNTsem=ca.std(ddof=1)/len(ca)**.5,cKD=cb.mean(),cKDsem=cb.std(ddof=1)/len(cb)**.5,
        cNTpts=ca.tolist(),cKDpts=cb.tolist(),cratio=cb.mean()/ca.mean(),
        cp=float(stats.ttest_ind(ca,cb,equal_var=False).pvalue)))
for m in R.met.unique():
    e={'met':m}
    for sc in ['pooled','Iso','Val','Leu']:
        row=R[(R.scope==sc)&(R.met==m)].iloc[0]
        e[sc]=[float(row.nrm_log2FC),float(row.nrm_p)]
    fig['pertracer'].append(e)
_json.dump(fig,open('figS10.json','w'))
print('\n=== wrote figS10.json')
