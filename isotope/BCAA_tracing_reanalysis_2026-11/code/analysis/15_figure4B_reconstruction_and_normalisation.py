import os as _os; REPO_ROOT = _os.environ.get("BCAT1_REPO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..", ".."))  # publication: repo-relative root
WORKBOOK = _os.environ.get("BCAT1_ACYLCOA_WORKBOOK") or (REPO_ROOT + "/isotope/Snyder_2026summary.xlsx")  # see DATA_AVAILABILITY.md
import pandas as pd, numpy as np, re, json
from scipy import stats
F=WORKBOOK
d=pd.read_excel(F,sheet_name='240911',header=None)
hA=[str(x) for x in d.iloc[5]]; A=d.iloc[6:81].reset_index(drop=True)
hS=[str(x) for x in d.iloc[161]]; S=d.iloc[162:237].reset_index(drop=True)
meta=pd.DataFrame({'sample':A[1].values,'line':A[2].values,'cond':A[3].values,'tracer':A[4].values})
SPEC=['Propionyl-CoA','Succinyl-CoA','Acetyl-CoA','CoASH','3HB-CoA','3HMG-CoA','Malonyl-CoA','Butyryl-CoA','Glutaryl-CoA']
ACYL=[s for s in SPEC if s!='CoASH']
# values: use the sheet's Sum(Peak Area) block for acyl species; CoASH from the same block
X=meta.copy()
for m in SPEC:
    i=[j for j,c in enumerate(hS) if c==m]
    X[m]=pd.to_numeric(S[i[0]],errors='coerce').values
X['totalCoA']=X[ACYL].sum(axis=1)+X['CoASH']
X=X[(X.tracer=='Leucine-C13')&(X.cond.isin(['K27M','KO']))].reset_index(drop=True)
X.to_csv('fig4b_leu_abundances.csv',index=False)
print(X.groupby(['line','cond']).size().to_string());print()

pub=pd.DataFrame([('Propionyl-CoA','BT245',1.3715,4.8703),('Propionyl-CoA','DIPGXIII',2.1568,4.0278),
('Succinyl-CoA','BT245',1.2087,5.0652),('Succinyl-CoA','DIPGXIII',1.2476,2.2092),
('Acetyl-CoA','BT245',-0.1978,1.1163),('Acetyl-CoA','DIPGXIII',1.7479,4.9395),
('CoASH','BT245',0.0851,0.4059),('CoASH','DIPGXIII',1.6881,4.6414),
('3HB-CoA','BT245',-0.4897,1.0491),('3HB-CoA','DIPGXIII',1.5112,4.0239),
('3HMG-CoA','BT245',-1.4843,3.2490),('3HMG-CoA','DIPGXIII',1.4602,3.3808),
('Malonyl-CoA','BT245',-1.1425,4.8913),('Malonyl-CoA','DIPGXIII',2.3673,7.4054),
('Butyryl-CoA','BT245',0.8874,5.0112),('Butyryl-CoA','DIPGXIII',-0.0458,0.1270),
('Glutaryl-CoA','BT245',0.0571,0.2048),('Glutaryl-CoA','DIPGXIII',-0.4171,2.0324)],
columns=['met','line','pub_log2FC','pub_mlog10p'])

rows=[]
for ln,lab in [('BT245','BT245'),('DIPG13','DIPGXIII')]:
    k=X[(X.line==ln)&(X.cond=='K27M')]; o=X[(X.line==ln)&(X.cond=='KO')]
    for m in SPEC:
        raw_fc=np.log2(k[m].mean()/o[m].mean())
        raw_p=stats.ttest_ind(k[m],o[m],equal_var=False).pvalue
        kn=k[m]/k.totalCoA; on=o[m]/o.totalCoA
        n_fc=np.log2(kn.mean()/on.mean()); n_p=stats.ttest_ind(kn,on,equal_var=False).pvalue
        rows.append(dict(line=lab,met=m,raw_log2FC=raw_fc,raw_mlog10p=-np.log10(raw_p),
            nrm_log2FC=n_fc,nrm_mlog10p=-np.log10(n_p),
            rawK=k[m].mean(),rawO=o[m].mean(),nrmK=kn.mean()*100,nrmO=on.mean()*100,
            rawKsem=k[m].sem(),rawOsem=o[m].sem(),nrmKsem=kn.sem()*100,nrmOsem=on.sem()*100,
            nrm_p=n_p,raw_p=raw_p,
            rawKpts=list(k[m].values),rawOpts=list(o[m].values),
            nrmKpts=list(kn.values*100),nrmOpts=list(on.values*100)))
R=pd.DataFrame(rows).merge(pub,on=['line','met'],how='left')
pd.set_option('display.width',320)
print('=== DOES MY RAW CALCULATION REPRODUCE FIGURE 4B?')
print(R[['line','met','raw_log2FC','pub_log2FC','raw_mlog10p','pub_mlog10p']].to_string(index=False,float_format=lambda x:f'{x:8.4f}'))
dl=(R.raw_log2FC-R.pub_log2FC).abs(); dp=(R.raw_mlog10p-R.pub_mlog10p).abs()
print(f'\n  log2FC: median |diff| = {dl.median():.4f}, max = {dl.max():.4f}   Pearson r = {R.raw_log2FC.corr(R.pub_log2FC):.5f}')
print(f'  -log10p: median |diff| = {dp.median():.4f}, max = {dp.max():.4f}   Pearson r = {R.raw_mlog10p.corr(R.pub_mlog10p):.5f}')
R.drop(columns=[c for c in R.columns if c.endswith('pts')]).to_csv('fig4b_comparison.csv',index=False)
json.dump(rows,open('fig4b_bars.json','w'),default=float)
