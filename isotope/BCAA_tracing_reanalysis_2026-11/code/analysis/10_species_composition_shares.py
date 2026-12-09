import os as _os; REPO_ROOT = _os.environ.get("BCAT1_REPO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..", ".."))  # publication: repo-relative root
WORKBOOK = _os.environ.get("BCAT1_ACYLCOA_WORKBOOK") or (REPO_ROOT + "/isotope/Snyder_2026summary.xlsx")  # see DATA_AVAILABILITY.md
import pandas as pd, numpy as np, re
from scipy import stats
F=WORKBOOK
def load(sheet,hdr,r0,r1,keys):
    d=pd.read_excel(F,sheet_name=sheet,header=None)
    h=[str(x) if pd.notna(x) else f'_{i}' for i,x in enumerate(d.iloc[hdr])]
    for i,k in keys.items(): h[i]=k
    A=d.iloc[r0:r1].copy(); A.columns=h; return A[A['line'].notna()].reset_index(drop=True)
A2=load('240911',5,6,81,{0:'sample',1:'id',2:'line',3:'cond',4:'tracer',5:'rep'})
A1=load('240312',5,6,56,{1:'sample',2:'line',3:'geno',4:'tracer'}); A1['cond']=A1['geno']
def cols(A,m):
    o=[]
    for c in A.columns:
        cs=str(c)
        if cs==m: o.append((0,c))
        else:
            mm=re.fullmatch(re.escape(m)+r' - 13C(\d+)',cs)
            if mm: o.append((int(mm.group(1)),c))
    return [c for _,c in sorted(o)]
SP=['Acetyl-CoA','Succinyl-CoA','3HMG-CoA','Malonyl-CoA','Butyryl-CoA','Propionyl-CoA','Glutaryl-CoA','Valeryl-CoA','3HB-CoA']
def shares(A,batch):
    rows=[]
    for _,r in A.iterrows():
        tot={}
        for m in SP:
            cc=cols(A,m)
            tot[m]=pd.to_numeric(r[cc],errors='coerce').fillna(0).sum() if cc else np.nan
        s=sum(v for v in tot.values() if pd.notna(v))
        d={'batch':batch,'line':r.line,'cond':r.cond,'tracer':r.tracer,'sample':r['sample']}
        for m in SP: d[m]=tot[m]/s*100 if s>0 else np.nan
        d['CoASH']=pd.to_numeric(r.get('CoASH'),errors='coerce')
        d['sum_acyl']=s
        rows.append(d)
    return pd.DataFrame(rows)
S=pd.concat([shares(A2,'240911'),shares(A1,'240312')],ignore_index=True)
S.to_csv('species_shares.csv',index=False)
pd.set_option('display.width',300)
print('=== % of total measured acyl-CoA signal, per condition (mean of per-sample shares)')
for (b,l,c),g in S.groupby(['batch','line','cond']):
    if len(g)<5: continue
    v=g[SP].mean().sort_values(ascending=False)
    print(f'\n{b} {l} {c}  (n={len(g)})')
    print('  '+'  '.join(f'{k.replace("-CoA",""):>9s}' for k in v.index))
    print('  '+'  '.join(f'{x:9.2f}' for x in v.values))
print('\n=== propionyl-CoA share, all conditions')
p=S.groupby(['batch','line','cond'])['Propionyl-CoA'].agg(['mean','std','count']).round(2)
print(p.to_string())
print('\n=== CoASH relative to total acyl-CoA signal')
S['coash_ratio']=S.CoASH/S.sum_acyl
print(S.groupby(['batch','line','cond']).coash_ratio.mean().round(3).to_string())
