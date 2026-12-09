import os as _os; REPO_ROOT = _os.environ.get("BCAT1_REPO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..", ".."))  # publication: repo-relative root
WORKBOOK = _os.environ.get("BCAT1_ACYLCOA_WORKBOOK") or (REPO_ROOT + "/isotope/Snyder_2026summary.xlsx")  # see DATA_AVAILABILITY.md
import pandas as pd, numpy as np, re, json
from scipy import stats
F=WORKBOOK
SP8=['Acetyl-CoA','3HMG-CoA','Butyryl-CoA','Succinyl-CoA','Malonyl-CoA','Propionyl-CoA','Glutaryl-CoA','3HB-CoA']
def idx(h,m):
    o=[]
    for i,c in enumerate(h):
        if c==m: o.append((0,i))
        else:
            mm=re.fullmatch(re.escape(m)+r' - 13C(\d+)',c)
            if mm: o.append((int(mm.group(1)),i))
    return [i for _,i in sorted(o)]
def load(sheet,hA,A0,A1,hS,S0,S1,keycols):
    d=pd.read_excel(F,sheet_name=sheet,header=None)
    ha=[str(x) for x in d.iloc[hA]]; hs=[str(x) for x in d.iloc[hS]]
    A=d.iloc[A0:A1].reset_index(drop=True); S=d.iloc[S0:S1].reset_index(drop=True)
    meta=pd.DataFrame({k:A[v].values for k,v in keycols.items()})
    out=meta.copy(); out['batch']=sheet
    # panel A: the sheet's own Sum(Peak Area) value
    ip=[i for i,c in enumerate(hs) if c=='Propionyl-CoA']
    out['sheet_sum_propionyl']=pd.to_numeric(S[ip[0]],errors='coerce').values
    # denominator: CoASH + all 8 acyl species, summed over every isotopologue column of the AUC block
    tot=np.zeros(len(A))
    for m in SP8:
        tot=tot+pd.to_numeric(A[idx(ha,m)].stack(),errors='coerce').groupby(level=0).sum().values
    ic=[i for i,c in enumerate(ha) if c=='CoASH']
    out['CoASH']=pd.to_numeric(A[ic[0]],errors='coerce').values
    out['totalCoA']=tot+out['CoASH'].values
    out['prop_frac_pct']=out['sheet_sum_propionyl']/out['totalCoA']*100
    return out
a=load('240911',5,6,81,161,162,237,{'sample':1,'line':2,'cond':3,'tracer':4})
b=load('240312',5,6,56,112,113,163,{'sample':1,'line':2,'cond':3,'tracer':4})
D=pd.concat([a,b],ignore_index=True)
D.to_csv('propionyl_bars_data.csv',index=False)
PAIRS=[('240312','BT245','K27M','KO','Isoleucine-C13','BT245 · batch 240312'),
       ('240312','BT245','K27M','KO','Valine-C13','BT245 · batch 240312'),
       ('240312','DIPG13','K27M','KO','Isoleucine-C13','DIPGXIII · batch 240312'),
       ('240312','DIPG13','K27M','KO','Valine-C13','DIPGXIII · batch 240312'),
       ('240911','BT245','K27M','KO','Leucine-C13','BT245 · batch 240911'),
       ('240911','DIPG13','K27M','KO','Leucine-C13','DIPGXIII · batch 240911'),
       ('240911','DIPG13','K27M-DM','KO-DM','Isoleucine-C13','DIPGXIII · DMEM'),
       ('240911','DIPG13','K27M-HPLM','KO-HPLM','Isoleucine-C13','DIPGXIII · HPLM')]
rows=[]
for bt,l,ck,co,tr,lab in PAIRS:
    x=D[(D.batch==bt)&(D.line==l)&(D.cond==ck)&(D.tracer==tr)]
    y=D[(D.batch==bt)&(D.line==l)&(D.cond==co)&(D.tracer==tr)]
    rows.append(dict(ctx=lab,tracer=tr.replace('-C13',''),nK=len(x),nO=len(y),
        rawK=x.sheet_sum_propionyl.mean(),rawKsem=x.sheet_sum_propionyl.sem(),
        rawO=y.sheet_sum_propionyl.mean(),rawOsem=y.sheet_sum_propionyl.sem(),
        raw_p=stats.ttest_ind(x.sheet_sum_propionyl,y.sheet_sum_propionyl,equal_var=False).pvalue,
        raw_FC=x.sheet_sum_propionyl.mean()/y.sheet_sum_propionyl.mean(),
        nrmK=x.prop_frac_pct.mean(),nrmKsem=x.prop_frac_pct.sem(),
        nrmO=y.prop_frac_pct.mean(),nrmOsem=y.prop_frac_pct.sem(),
        nrm_p=stats.ttest_ind(x.prop_frac_pct,y.prop_frac_pct,equal_var=False).pvalue,
        nrm_FC=x.prop_frac_pct.mean()/y.prop_frac_pct.mean(),
        rawKpts=list(x.sheet_sum_propionyl.values),rawOpts=list(y.sheet_sum_propionyl.values),
        nrmKpts=list(x.prop_frac_pct.values),nrmOpts=list(y.prop_frac_pct.values)))
R=pd.DataFrame(rows)
pd.set_option('display.width',320)
print(R[['ctx','tracer','nK','nO','rawK','rawO','raw_FC','raw_p','nrmK','nrmO','nrm_FC','nrm_p']].to_string(index=False,float_format=lambda x:f'{x:12.4f}'))
json.dump(rows,open('propionyl_bars.json','w'),default=float)
R.drop(columns=['rawKpts','rawOpts','nrmKpts','nrmOpts']).to_csv('propionyl_bars_summary.csv',index=False)
