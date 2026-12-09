# 26_replication_HPLM_vs_DM.py
# The entry-vs-output signature in two independent conditions:
# the C5 ester carries isoleucine carbon identically in K27M and KO (ratio 1.00 in both),
# while every downstream node diverges.
# Needs: hplm_nodes.csv (11), dmko_nodes.json (24)
# Outputs: replication.json
import pandas as pd, json
h=pd.read_csv('hplm_nodes.csv'); h=h[h['mode']==h['mode'].unique()[0]]
d=json.load(open('dmko_nodes.json'))
rows=[]
for m in ['Valeryl-CoA','Propionyl-CoA','Succinyl-CoA','3HMG-CoA']:
    hh=h[h.met==m].iloc[0]; dd=next(r for r in d if r['met']==m)
    rows.append(dict(met=m,label=dd['label'],hK=float(hh.fracK),hO=float(hh.fracO),hp=float(hh.p_frac),
                     dK=dd['fracK'],dO=dd['fracO'],dp=dd['p_frac']))
json.dump(rows,open('replication.json','w'),default=float)
for r in rows:
    rh='n.d.' if r['hO']<=0 else f"{r['hK']/r['hO']:.2f}x"; rd='n.d.' if r['dO']<=0 else f"{r['dK']/r['dO']:.2f}x"
    print(f"{r['label']:20s} HPLM {r['hK']:6.2f}/{r['hO']:5.2f} = {rh:>6s}   DM {r['dK']:6.2f}/{r['dO']:5.2f} = {rd:>6s}")
