# 23_K27M_vs_KO_DM_ten_channel_composition.py
# Same contrast with the TEN-channel denominator (valeryl included), which is the defensible one.
# Reports both denominators side by side; the switch is a constant +0.527 log2 on all nine
# shared species, so rankings are preserved but the zero point (and three signs) move.
# Needs: dmko_abundances.csv (script 22)
# Outputs: dmko_composition10.csv, dmko_bars10.json
import pandas as pd, numpy as np, json
from scipy import stats
K=pd.read_csv('dmko_abundances.csv'); K['tot10']=K.totalCoA+K['Valeryl-CoA']
SPEC=['Acetyl-CoA','3HMG-CoA','Succinyl-CoA','Butyryl-CoA','CoASH','Glutaryl-CoA','Malonyl-CoA','Propionyl-CoA','3HB-CoA','Valeryl-CoA']
a=K[K.grp=='K27M']; b=K[K.grp=='KO']
rows=[]
for m in SPEC:
    xn=a[m]/a.tot10*100; yn=b[m]/b.tot10*100
    x9=a[m]/a.totalCoA*100; y9=b[m]/b.totalCoA*100
    rows.append(dict(met=m,nrmK=xn.mean(),nrmKsem=xn.sem(),nrmO=yn.mean(),nrmOsem=yn.sem(),
        nrm_log2FC=np.log2(xn.mean()/yn.mean()),nrm_p=stats.ttest_ind(xn,yn,equal_var=False).pvalue,
        n9_log2FC=(np.log2(x9.mean()/y9.mean()) if m!='Valeryl-CoA' else float('nan')),
        n9_p=(stats.ttest_ind(x9,y9,equal_var=False).pvalue if m!='Valeryl-CoA' else float('nan')),
        rawK=a[m].mean(),rawO=b[m].mean(),raw_log2FC=np.log2(a[m].mean()/b[m].mean()),
        raw_p=stats.ttest_ind(a[m],b[m],equal_var=False).pvalue,
        nrmKpts=list(xn.values),nrmOpts=list(yn.values)))
R=pd.DataFrame(rows)
pd.set_option('display.width',300)
print('=== composition, denominator = TEN species (valeryl included); log2FC = K27M / KO')
print(R[['met','nrmK','nrmO','nrm_log2FC','nrm_p','n9_log2FC','n9_p','raw_log2FC','raw_p']].sort_values('nrm_log2FC',ascending=False).to_string(index=False,float_format=lambda x:f'{x:10.4f}'))
R.drop(columns=['nrmKpts','nrmOpts']).to_csv('dmko_composition10.csv',index=False)
json.dump(rows,open('dmko_bars10.json','w'),default=float)
print()
print(f"  shift between denominators (should be constant for the 9 shared species): "
      f"{np.nanmean(R.nrm_log2FC[:-1]-R.n9_log2FC[:-1]):.4f} ± {np.nanstd(R.nrm_log2FC[:-1]-R.n9_log2FC[:-1]):.4f}")
