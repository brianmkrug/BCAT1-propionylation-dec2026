import pandas as pd, numpy as np, json
from scipy import stats
C=pd.read_csv('mid_corrected_all.csv',dtype={'batch':str})
lim=json.load(open('noise_ceiling.json'))
pd.set_option('display.width',320)
MC=[f'M{i}' for i in range(0,9)]

print('=== WHICH ISOTOPOLOGUES ARE GENUINELY ABOVE NOISE  (threshold = unlabeled mean+2SD, per batch x species)')
print('    flag: *** >5x ceiling, ** >2x, * >1x, . below ceiling\n')
for tr in ['Isoleucine-C13','Valine-C13','Leucine-C13']:
    print(f'--- {tr}')
    sub=C[C.tracer==tr]
    for (b,l,c),g in sub.groupby(['batch','line','cond']):
        line=[]
        for m in ['Valeryl-CoA','Butyryl-CoA','Propionyl-CoA','Succinyl-CoA','Acetyl-CoA','3HMG-CoA','3HB-CoA','Glutaryl-CoA','Malonyl-CoA']:
            gg=g[g.met==m]
            if not len(gg): continue
            ce=lim.get(f'{b}|{m}',np.nan)
            best=None
            for i in range(1,9):
                col=f'M{i}'
                if col not in gg or gg[col].isna().all(): continue
                v=gg[col].mean()
                if v>ce and (best is None or v>best[1]): best=(col,v)
            for i in range(1,9):
                col=f'M{i}'
                if col not in gg or gg[col].isna().all(): continue
                v=gg[col].mean()
                if v<=ce: continue
                f='***' if v>5*ce else ('**' if v>2*ce else '*')
                line.append(f'{m.replace("-CoA","")}:{col}={v:.1f}{f}')
        print(f'  {b} {l:7s} {c:13s} ', '  '.join(line) if line else '(nothing above noise)')
    print()
