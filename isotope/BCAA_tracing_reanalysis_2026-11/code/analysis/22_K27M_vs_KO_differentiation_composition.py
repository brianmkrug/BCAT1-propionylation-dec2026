# 22_K27M_vs_KO_differentiation_composition.py
# DIPGXIII, differentiation medium, K27M-DM vs KO-DM, [U-13C6]isoleucine, n = 5 v 5.
# Loading, the CoASH test, and the valeryl-denominator problem: the C5 channel is 12.9% of the
# K27M pool and 39.6% of the KO pool, so the nine-channel convention is not usable here.
# Outputs: dmko_abundances.csv, dmko_composition.csv, dmko_bars.json
import os as _os; REPO_ROOT = _os.environ.get("BCAT1_REPO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..", ".."))  # publication: repo-relative root
WORKBOOK = _os.environ.get("BCAT1_ACYLCOA_WORKBOOK") or (REPO_ROOT + "/isotope/Snyder_2026summary.xlsx")  # see DATA_AVAILABILITY.md
import pandas as pd, numpy as np, json
from scipy import stats
F=WORKBOOK
d=pd.read_excel(F,sheet_name='240911',header=None)
hS=[str(x) for x in d.iloc[161]]; S=d.iloc[162:237].reset_index(drop=True)
A=d.iloc[6:81].reset_index(drop=True)
SPEC=['Acetyl-CoA','3HMG-CoA','Succinyl-CoA','Butyryl-CoA','CoASH','Glutaryl-CoA','Malonyl-CoA','Propionyl-CoA','3HB-CoA']
ACYL=[s for s in SPEC if s!='CoASH']
X=pd.DataFrame({'sid':pd.to_numeric(A[0],errors='coerce').values,'sample':A[1].values,'line':A[2].values,'cond':A[3].values,'tracer':A[4].values})
for m in SPEC+['Valeryl-CoA']:
    i=[j for j,c in enumerate(hS) if c==m]
    X[m]=pd.to_numeric(S[i[0]],errors='coerce').values
X['totalCoA']=X[ACYL].sum(axis=1)+X['CoASH']
K=X[(X.line=='DIPG13')&(X.tracer=='Isoleucine-C13')&(X.cond.isin(['K27M-DM','KO-DM']))].copy()
K['grp']=np.where(K.cond=='K27M-DM','K27M','KO')
K.to_csv('dmko_abundances.csv',index=False)
print(K.groupby('grp').size().to_dict())
a=K[K.grp=='K27M']; b=K[K.grp=='KO']
print('\n=== LOADING (KO / K27M, both in differentiation medium)')
print(f"  total CoA  K27M {a.totalCoA.mean()/1e6:7.2f}  KO {b.totalCoA.mean()/1e6:7.2f}  x{b.totalCoA.mean()/a.totalCoA.mean():.3f}  p={stats.ttest_ind(a.totalCoA,b.totalCoA,equal_var=False).pvalue:.4f}")
fa=a.CoASH/a.totalCoA*100; fb=b.CoASH/b.totalCoA*100
print(f"  CoASH as % of total CoA: K27M {fa.mean():.2f}%  KO {fb.mean():.2f}%  x{fb.mean()/fa.mean():.3f}  p={stats.ttest_ind(fa,fb,equal_var=False).pvalue:.4f}")
rows=[]
for m in SPEC:
    xn=a[m]/a.totalCoA*100; yn=b[m]/b.totalCoA*100
    x10=a[m]/(a.totalCoA+a['Valeryl-CoA'])*100; y10=b[m]/(b.totalCoA+b['Valeryl-CoA'])*100
    rows.append(dict(met=m,rawK=a[m].mean(),rawO=b[m].mean(),
        raw_log2FC=np.log2(a[m].mean()/b[m].mean()),raw_p=stats.ttest_ind(a[m],b[m],equal_var=False).pvalue,
        nrmK=xn.mean(),nrmKsem=xn.sem(),nrmO=yn.mean(),nrmOsem=yn.sem(),
        nrm_log2FC=np.log2(xn.mean()/yn.mean()),nrm_p=stats.ttest_ind(xn,yn,equal_var=False).pvalue,
        v10_log2FC=np.log2(x10.mean()/y10.mean()),
        nrmKpts=list(xn.values),nrmOpts=list(yn.values)))
R=pd.DataFrame(rows)
pd.set_option('display.width',300)
print('\n=== COMPOSITION, % of total CoA  (log2FC = K27M / KO, matching Fig 4B orientation)')
print(R[['met','rawK','rawO','raw_log2FC','raw_p','nrmK','nrmO','nrm_log2FC','nrm_p','v10_log2FC']].sort_values('nrm_log2FC',ascending=False).to_string(index=False,float_format=lambda x:f'{x:11.4f}'))
R.drop(columns=['nrmKpts','nrmOpts']).to_csv('dmko_composition.csv',index=False)
json.dump(rows,open('dmko_bars.json','w'),default=float)
