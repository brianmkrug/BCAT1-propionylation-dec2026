import os as _os; REPO_ROOT = _os.environ.get("BCAT1_REPO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..", ".."))  # publication: repo-relative root
WORKBOOK = _os.environ.get("BCAT1_ACYLCOA_WORKBOOK") or (REPO_ROOT + "/isotope/Snyder_2026summary.xlsx")  # see DATA_AVAILABILITY.md
import pandas as pd, numpy as np, re
from scipy import stats
F=WORKBOOK
def grab(sheet,hdr,r0,r1,keys):
    d=pd.read_excel(F,sheet_name=sheet,header=None)
    h=[str(x) if pd.notna(x) else f'_{i}' for i,x in enumerate(d.iloc[hdr])]
    for i,k in keys.items(): h[i]=k
    A=d.iloc[r0:r1].copy(); A.columns=h
    return A[A['line'].notna()].reset_index(drop=True)
A2=grab('240911',5,6,81,{0:'sample',1:'id',2:'line',3:'cond',4:'tracer'})
A1=grab('240312',5,6,56,{1:'sample',2:'line',3:'cond',4:'tracer'})
SP=['Acetyl-CoA','3HMG-CoA','Butyryl-CoA','Succinyl-CoA','Malonyl-CoA','Propionyl-CoA','Glutaryl-CoA','3HB-CoA']
def prep(A,b):
    A=A.copy(); A['batch']=b; A['CoASH']=pd.to_numeric(A['CoASH'],errors='coerce')
    def cols(m):
        o=[]
        for c in A.columns:
            cs=str(c)
            if cs==m: o.append((0,c))
            else:
                mm=re.fullmatch(re.escape(m)+r' - 13C(\d+)',cs)
                if mm: o.append((int(mm.group(1)),c))
        return [c for _,c in sorted(o)]
    for m in SP: A[m]=pd.to_numeric(A[cols(m)].stack(),errors='coerce').groupby(level=0).sum()
    A['totalCoA']=A[SP].sum(axis=1)+A.CoASH
    return A
A=pd.concat([prep(A2,'240911'),prep(A1,'240312')],ignore_index=True)
PAIRS=[('240312','BT245','K27M','KO','Isoleucine-C13','BT245 b1'),
       ('240312','BT245','K27M','KO','Valine-C13','BT245 b1'),
       ('240312','DIPG13','K27M','KO','Isoleucine-C13','DIPGXIII b1'),
       ('240312','DIPG13','K27M','KO','Valine-C13','DIPGXIII b1'),
       ('240911','BT245','K27M','KO','Leucine-C13','BT245 b2'),
       ('240911','DIPG13','K27M','KO','Leucine-C13','DIPGXIII b2'),
       ('240911','DIPG13','K27M-DM','KO-DM','Isoleucine-C13','DIPGXIII DMEM'),
       ('240911','DIPG13','K27M-HPLM','KO-HPLM','Isoleucine-C13','DIPGXIII HPLM')]
rows=[]
for b,l,ck,co,tr,lab in PAIRS:
    x=A[(A.batch==b)&(A.line==l)&(A.cond==ck)&(A.tracer==tr)]
    y=A[(A.batch==b)&(A.line==l)&(A.cond==co)&(A.tracer==tr)]
    raw=x['Propionyl-CoA'].mean()/y['Propionyl-CoA'].mean()
    praw=stats.ttest_ind(x['Propionyl-CoA'],y['Propionyl-CoA'],equal_var=False).pvalue
    xn=x['Propionyl-CoA']/x.totalCoA; yn=y['Propionyl-CoA']/y.totalCoA
    nor=xn.mean()/yn.mean(); pn=stats.ttest_ind(xn,yn,equal_var=False).pvalue
    load=y.CoASH.mean()/x.CoASH.mean(); pl=stats.ttest_ind(x.CoASH,y.CoASH,equal_var=False).pvalue
    loadT=y.totalCoA.mean()/x.totalCoA.mean()
    rows.append(dict(context=lab,tracer=tr[:3],nK=len(x),nO=len(y),
        coash_ratio=load,p_load=pl,totalCoA_ratio=loadT,
        raw_FC=raw,p_raw=praw,norm_FC=nor,p_norm=pn,
        flips=(raw-1)*(nor-1)<0))
R=pd.DataFrame(rows)
pd.set_option('display.width',300)
print('=== TRACER-MATCHED 5 vs 5, K27M vs KO  (FC = K27M / KO, >1 supports Fig 4B)')
print(R.to_string(index=False,float_format=lambda x:f'{x:8.4f}'))
R.to_csv('matched_pairs.csv',index=False)
print()
print('=== effect of the fix: pooled-tracer vs tracer-matched, propionyl norm_FC')
old={'BT245 b1':1.05,'DIPGXIII b1':5.17,'BT245 b2':2.73,'DIPGXIII b2':1.66,'DIPGXIII DMEM':0.92,'DIPGXIII HPLM':0.75}
for k,v in old.items():
    m=R[(R.context==k)]
    s='  '.join(f'{t}:{f:.2f}' for t,f in zip(m.tracer,m.norm_FC))
    print(f'  {k:16s} pooled {v:5.2f}   matched -> {s}')
