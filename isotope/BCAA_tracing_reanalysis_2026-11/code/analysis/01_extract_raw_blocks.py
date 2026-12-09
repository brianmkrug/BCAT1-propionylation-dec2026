import os as _os; REPO_ROOT = _os.environ.get("BCAT1_REPO") or _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "..", ".."))  # publication: repo-relative root
WORKBOOK = _os.environ.get("BCAT1_ACYLCOA_WORKBOOK") or (REPO_ROOT + "/isotope/Snyder_2026summary.xlsx")  # see DATA_AVAILABILITY.md
import pandas as pd, numpy as np, re, json
F=WORKBOOK
d1=pd.read_excel(F,sheet_name='240312',header=None)
d2=pd.read_excel(F,sheet_name='240911',header=None)

def grab(d,hdr,r0,r1,keymap):
    h=[str(x) if pd.notna(x) else f'_{i}' for i,x in enumerate(d.iloc[hdr])]
    b=d.iloc[r0:r1].copy(); b.columns=h
    b=b.rename(columns=keymap)
    b=b[b['line'].notna()].reset_index(drop=True)
    return b

k1={'Sample':'sample','Cell line':'line','Genotype':'geno','Condition':'tracer'}
A1=grab(d1,5,6,56,k1);  E1=grab(d1,59,60,110,k1)
A1['batch']=E1['batch']='240312'; A1['cond']=A1['geno']; E1['cond']=E1['geno']

h2={'Sample #':'sample'}
def grab2(d,hdr,r0,r1):
    h=[str(x) if pd.notna(x) else f'_{i}' for i,x in enumerate(d.iloc[hdr])]
    h[0]='sample'; h[1]='id'; h[2]='line'; h[3]='cond'; h[4]='tracer'; h[5]='rep'; h[6]='prep'; h[7]='n2'
    b=d.iloc[r0:r1].copy(); b.columns=h
    b=b[b['id'].notna()].reset_index(drop=True); return b
A2=grab2(d2,5,6,81); E2=grab2(d2,83,84,159)
A2['batch']=E2['batch']='240911'
# genotype from cond string
def geno(c):
    c=str(c)
    if c.startswith('KO'): return 'KO'
    return 'K27M'
A2['geno']=A2['cond'].map(geno); E2['geno']=E2['cond'].map(geno)
A2['tracer']=A2['tracer'].replace({'Unlabeled':'unlabel'})
E2['tracer']=E2['tracer'].replace({'Unlabeled':'unlabel'})

MET=['3HB-CoA','3HMG-CoA','Acetyl-CoA','Butyryl-CoA','Glutaryl-CoA','Malonyl-CoA','Propionyl-CoA','Succinyl-CoA','Valeryl-CoA','Acetoacetyl-CoA','Crotonoyl-CoA','2M2PE-CoA','Lactyl-CoA']
def cols(df,m):
    out=[]
    for c in df.columns:
        cs=str(c)
        if cs==m: out.append((0,c))
        else:
            mm=re.fullmatch(re.escape(m)+r' - 13C(\d+)',cs) or re.fullmatch(re.escape(m)+r' M(\d+)',cs)
            if mm: out.append((int(mm.group(1)),c))
    return sorted(out)

def tidy(df,kind):
    rows=[]
    meta=['batch','line','geno','cond','tracer','sample']
    for m in MET:
        cc=cols(df,m)
        if not cc: continue
        for _,r in df.iterrows():
            v={k:int(k) if False else k for k in []}
            d={k:r.get(k) for k in meta}
            d['met']=m; d['kind']=kind
            any_v=False
            for k,c in cc:
                x=pd.to_numeric(r[c],errors='coerce')
                d[f'M{k}']=x
                if pd.notna(x): any_v=True
            if any_v: rows.append(d)
    return pd.DataFrame(rows)

AUC=pd.concat([tidy(A1,'auc'),tidy(A2,'auc')],ignore_index=True)
ENR=pd.concat([tidy(E1,'enr'),tidy(E2,'enr')],ignore_index=True)
AUC.to_csv('auc_all.csv',index=False); ENR.to_csv('enr_all.csv',index=False)
print('AUC',AUC.shape,'ENR',ENR.shape)
print(AUC.groupby(['batch','line','geno','tracer']).size().to_string())
