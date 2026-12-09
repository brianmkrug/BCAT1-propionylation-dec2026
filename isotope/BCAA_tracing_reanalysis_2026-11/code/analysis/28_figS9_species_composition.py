# 28_figS9_normalised_abundance_by_species.py
# Fig S9 (revised): each CoA species as a percentage of the total CoA pool,
# K27M vs KO, in both cell lines, leucine arm of batch 240911.
# Outputs: figS9_species.json
import pandas as pd, numpy as np, json
from scipy import stats
X=pd.read_csv('fig4b_leu_abundances.csv')
SPEC=['Propionyl-CoA','Succinyl-CoA','Acetyl-CoA','CoASH','3HB-CoA','3HMG-CoA',
      'Malonyl-CoA','Butyryl-CoA','Glutaryl-CoA']
LINES=[('BT245','BT245'),('DIPG13','DIPGXIII')]
recs=[]
for m in SPEC:
    rec={'met':m,'lines':{}}
    lfcs=[]
    for key,disp in LINES:
        s=X[X.line==key]
        a=(s[s.cond=='K27M'][m]/s[s.cond=='K27M'].totalCoA*100).values
        b=(s[s.cond=='KO'][m]/s[s.cond=='KO'].totalCoA*100).values
        p=float(stats.ttest_ind(a,b,equal_var=False).pvalue)
        lfc=float(np.log2(a.mean()/b.mean())) if b.mean()>0 and a.mean()>0 else float('nan')
        lfcs.append(lfc)
        rec['lines'][disp]=dict(
            k=dict(m=float(a.mean()),sem=float(a.std(ddof=1)/len(a)**.5),pts=[float(v) for v in a]),
            o=dict(m=float(b.mean()),sem=float(b.std(ddof=1)/len(b)**.5),pts=[float(v) for v in b]),
            p=p,log2FC=lfc)
    rec['mean_lfc']=float(np.nanmean(lfcs))
    rec['nsig']=sum(1 for key,disp in LINES if rec['lines'][disp]['p']<0.05)
    recs.append(rec)
# propionyl pinned top, then by descending mean log2(K27M/KO)
recs.sort(key=lambda r:(r['met']!='Propionyl-CoA', -r['mean_lfc']))
json.dump(recs,open('figS9_species.json','w'))
print(f"{'species':14s} {'BT245 K27M':>11s} {'BT245 KO':>9s} {'p':>9s} | {'DIPG K27M':>10s} {'DIPG KO':>9s} {'p':>9s} | {'mean lfc':>8s} sig")
for r in recs:
    b=r['lines']['BT245']; d=r['lines']['DIPGXIII']
    print(f"{r['met']:14s} {b['k']['m']:11.3f} {b['o']['m']:9.3f} {b['p']:9.4f} | "
          f"{d['k']['m']:10.3f} {d['o']['m']:9.3f} {d['p']:9.4f} | {r['mean_lfc']:+8.2f} {r['nsig']}/2")
