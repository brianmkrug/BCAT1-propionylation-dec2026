# 20_isoleucine_branch_differentiation.py
# Isoleucine-branch nodes for the stem-cell vs differentiation contrast:
# pool / total CoA (stem cell = 1), labelled sub-bar, and the corrected skeleton isotopologue.
# Join key is the numeric Sample # ('sid').
# Needs: dm_abundances.csv (script 19), mid_corrected_all.csv (script 02)
# Outputs: dm_nodes.csv, dm_nodes.json
import pandas as pd, numpy as np, json
from scipy import stats
K=pd.read_csv('dm_abundances.csv')
C=pd.read_csv('mid_corrected_all.csv',dtype={'batch':str})
C=C[(C.batch=='240911')&(C.line=='DIPG13')&(C.tracer=='Isoleucine-C13')].copy()
MC=[f'M{i}' for i in range(9)]
NODES=[('Valeryl-CoA','M5','C5-acyl-CoA','M+5  2-methylbutyryl'),
       ('Propionyl-CoA','M3','Propionyl-CoA','M+3'),
       ('Succinyl-CoA','M3','Succinyl-CoA','M+3'),
       ('3HMG-CoA','M2','HMG-CoA cytosolic','M+2')]
rows=[]
for met,iso,lab,sub in NODES:
    s=K.copy()
    s['val']=s[met]/s['totalCoA']
    s=s.merge(C[C.met==met][['sample']+MC].rename(columns={'sample':'sid'}),on='sid',how='left')
    base=s[s.grp=='SC']['val'].mean(); s['n']=s['val']/base; s['lab']=s['n']*s[iso]/100.0
    x=s[s.grp=='SC']; y=s[s.grp=='DM']
    assert x[iso].notna().sum()==5 and y[iso].notna().sum()==5,(met,x[iso].notna().sum(),y[iso].notna().sum())
    rows.append(dict(met=met,iso=iso,label=lab,sub=sub,
        totSC=x['n'].mean(),totSCsem=x['n'].sem(),totDM=y['n'].mean(),totDMsem=y['n'].sem(),
        p_tot=stats.ttest_ind(x['n'],y['n'],equal_var=False).pvalue,
        labSC=x['lab'].mean(),labDM=y['lab'].mean(),
        p_lab=stats.ttest_ind(x['lab'],y['lab'],equal_var=False).pvalue,
        fracSC=x[iso].mean(),fracSCsem=x[iso].sem(),fracDM=y[iso].mean(),fracDMsem=y[iso].sem(),
        p_frac=stats.ttest_ind(x[iso],y[iso],equal_var=False).pvalue,
        totSCpts=list(x['n'].values),totDMpts=list(y['n'].values),
        fracSCpts=list(x[iso].values),fracDMpts=list(y[iso].values)))
R=pd.DataFrame(rows)
pd.set_option('display.width',330)
print('=== Isoleucine branch, DIPGXIII K27M: stem-cell (shNT) vs differentiation (DM), pool / total CoA, SC = 1.00')
print(R[['label','iso','totDM','p_tot','fracSC','fracDM','p_frac','labSC','labDM','p_lab']].to_string(index=False,float_format=lambda x:f'{x:9.4f}'))
R.drop(columns=[c for c in R.columns if c.endswith('pts')]).to_csv('dm_nodes.csv',index=False)
json.dump(rows,open('dm_nodes.json','w'),default=float)
# conversion ratios
print()
for num,den,nm in [('Propionyl-CoA','Valeryl-CoA','propionyl/C5'),('Succinyl-CoA','Propionyl-CoA','succinyl/propionyl')]:
    a=next(r for r in rows if r['met']==num); b=next(r for r in rows if r['met']==den)
    print(f"  labelled-fraction ratio {nm:20s} SC {a['fracSC']/b['fracSC']:.3f}   DM {a['fracDM']/b['fracDM']:.3f}")
