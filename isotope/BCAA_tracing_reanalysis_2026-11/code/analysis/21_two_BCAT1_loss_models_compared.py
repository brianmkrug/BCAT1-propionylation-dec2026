# 21_two_BCAT1_loss_models_compared.py
# shBCAT1 and differentiation, both against the SAME shNT isoleucine arm (5 v 5 each).
# Shows the pool-composition profiles are uncorrelated while the branch enrichments converge.
# Needs: shbcat1_abundances.csv (16), dm_abundances.csv (19), s4v2_bars.json (17), dm_nodes.json (20)
# Outputs: dm_cmp.json
import pandas as pd, numpy as np, json
from scipy import stats
# side-by-side: two routes to losing BCAT1, both vs the same shNT isoleucine arm
K=pd.read_csv('shbcat1_abundances.csv'); K=K[K.tracer=='Isoleucine-C13']
D=pd.read_csv('dm_abundances.csv')
SPEC=['Acetyl-CoA','3HMG-CoA','Succinyl-CoA','Butyryl-CoA','CoASH','Glutaryl-CoA','Malonyl-CoA','Propionyl-CoA','3HB-CoA']
out=[]
for m in SPEC:
    a=K[K.cond=='K27M-shNT']; b=K[K.cond=='K27M-shBCAT1']; c=D[D.grp=='DM']
    kn=b[m]/b.totalCoA*100; sn=a[m]/a.totalCoA*100; dn=c[m]/c.totalCoA*100
    out.append(dict(met=m,kd=np.log2(kn.mean()/sn.mean()),kd_p=stats.ttest_ind(sn,kn,equal_var=False).pvalue,
                    dm=np.log2(dn.mean()/sn.mean()),dm_p=stats.ttest_ind(sn,dn,equal_var=False).pvalue))
R=pd.DataFrame(out).sort_values('dm')
print('=== composition log2FC vs the SAME shNT isoleucine arm (n=5 each)')
print(R.to_string(index=False,float_format=lambda x:f'{x:8.3f}'))
print(f"\n  correlation of the two profiles: r = {R.kd.corr(R.dm):.3f}")
json.dump(out,open('dm_cmp.json','w'),default=float)
# node enrichment side by side
S4=json.load(open('s4v2_bars.json')); DN=json.load(open('dm_nodes.json'))
print('\n=== isoleucine-branch labelled fraction (%), same shNT reference')
print(f"{'node':20s} {'shNT':>8s} {'shBCAT1':>9s} {'DM':>8s}")
for n in DN:
    k=next(r for r in S4 if r['tracer']=='Iso' and r['met']==n['met'])
    print(f"{n['label']:20s} {n['fracSC']:8.2f} {k['fracKD']:9.2f} {n['fracDM']:8.2f}")
print('\n=== isoleucine-branch normalised pool (shNT = 1.00)')
print(f"{'node':20s} {'shBCAT1':>9s} {'DM':>8s}")
for n in DN:
    k=next(r for r in S4 if r['tracer']=='Iso' and r['met']==n['met'])
    print(f"{n['label']:20s} {k['totKD']:9.2f} {n['totDM']:8.2f}")
