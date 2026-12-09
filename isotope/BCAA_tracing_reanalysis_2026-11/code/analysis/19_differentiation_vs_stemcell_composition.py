# 19_differentiation_vs_stemcell_composition.py
# DIPGXIII K27M, batch 240911, [U-13C6]isoleucine arm only.
# K27M-shNT (stem-cell medium) vs K27M-DM (differentiation medium, BCAT1 expression lost).
# Loading, the CoASH-denominator test, and all nine species as % of total CoA.
# Outputs: dm_abundances.csv, dm_composition.csv, dm_bars.json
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
K=X[(X.line=='DIPG13')&(X.tracer=='Isoleucine-C13')&(X.cond.isin(['K27M-shNT','K27M-DM']))].copy()
K['grp']=np.where(K.cond=='K27M-shNT','SC','DM')
K.to_csv('dm_abundances.csv',index=False)
print(K.groupby('grp').size().to_dict())
a=K[K.grp=='SC']; b=K[K.grp=='DM']
print('\n=== LOADING')
print(f"  total CoA  SC {a.totalCoA.mean()/1e6:7.2f}  DM {b.totalCoA.mean()/1e6:7.2f}  x{b.totalCoA.mean()/a.totalCoA.mean():.3f}  p={stats.ttest_ind(a.totalCoA,b.totalCoA,equal_var=False).pvalue:.2e}")
print(f"  CoASH      SC {a.CoASH.mean()/1e6:7.2f}  DM {b.CoASH.mean()/1e6:7.2f}  x{b.CoASH.mean()/a.CoASH.mean():.3f}  p={stats.ttest_ind(a.CoASH,b.CoASH,equal_var=False).pvalue:.2e}")
fa=a.CoASH/a.totalCoA*100; fb=b.CoASH/b.totalCoA*100
print(f"  CoASH as % of total CoA: SC {fa.mean():.2f}%  DM {fb.mean():.2f}%  x{fb.mean()/fa.mean():.3f}  p={stats.ttest_ind(fa,fb).pvalue:.4f}  <-- is CoASH a fair denominator?")
# valeryl sensitivity
K['tot10']=K.totalCoA+K['Valeryl-CoA']
print(f"  total CoA incl. valeryl x{b.totalCoA.add(b['Valeryl-CoA']).mean()/a.totalCoA.add(a['Valeryl-CoA']).mean():.3f}")
rows=[]
for m in SPEC:
    xn=a[m]/a.totalCoA*100; yn=b[m]/b.totalCoA*100
    x10=a[m]/(a.totalCoA+a['Valeryl-CoA'])*100; y10=b[m]/(b.totalCoA+b['Valeryl-CoA'])*100
    rows.append(dict(met=m,rawSC=a[m].mean(),rawDM=b[m].mean(),
        raw_log2FC=np.log2(b[m].mean()/a[m].mean()),raw_p=stats.ttest_ind(a[m],b[m],equal_var=False).pvalue,
        nrmSC=xn.mean(),nrmSCsem=xn.sem(),nrmDM=yn.mean(),nrmDMsem=yn.sem(),
        nrm_log2FC=np.log2(yn.mean()/xn.mean()),nrm_p=stats.ttest_ind(xn,yn,equal_var=False).pvalue,
        v10_log2FC=np.log2(y10.mean()/x10.mean()),
        nrmSCpts=list(xn.values),nrmDMpts=list(yn.values)))
R=pd.DataFrame(rows)
pd.set_option('display.width',300)
print('\n=== COMPOSITION, % of total CoA (log2FC = DM / SC)')
print(R[['met','rawSC','rawDM','raw_log2FC','raw_p','nrmSC','nrmDM','nrm_log2FC','nrm_p','v10_log2FC']].sort_values('nrm_log2FC').to_string(index=False,float_format=lambda x:f'{x:11.4f}'))
R.drop(columns=['nrmSCpts','nrmDMpts']).to_csv('dm_composition.csv',index=False)
json.dump(rows,open('dm_bars.json','w'),default=float)
