# 24_isoleucine_branch_K27M_vs_KO_DM.py
# Isoleucine-branch nodes for K27M-DM vs KO-DM under both denominators.
# NOTE: 3HMG M+2 returns exactly 0.00 in all five KO replicates (NNLS boundary = below
# detection). A t-test against a zero-variance group is degenerate; report that node
# qualitatively, not with the printed p value.
# Needs: dmko_abundances.csv (22), mid_corrected_all.csv (02)
# Outputs: dmko_nodes.csv, dmko_nodes.json
import pandas as pd, numpy as np, json
from scipy import stats
K=pd.read_csv('dmko_abundances.csv')
K['tot10']=K.totalCoA+K['Valeryl-CoA']
C=pd.read_csv('mid_corrected_all.csv',dtype={'batch':str})
C=C[(C.batch=='240911')&(C.line=='DIPG13')&(C.tracer=='Isoleucine-C13')].copy()
MC=[f'M{i}' for i in range(9)]
NODES=[('Valeryl-CoA','M5','C5-acyl-CoA','M+5  2-methylbutyryl'),
       ('Propionyl-CoA','M3','Propionyl-CoA','M+3'),
       ('Succinyl-CoA','M3','Succinyl-CoA','M+3'),
       ('3HMG-CoA','M2','HMG-CoA cytosolic','M+2')]
for DEN in ['tot10','totalCoA']:
    rows=[]
    for met,iso,lab,sub in NODES:
        s=K.copy(); s['val']=s[met]/s[DEN]
        s=s.merge(C[C.met==met][['sample']+MC].rename(columns={'sample':'sid'}),on='sid',how='left')
        base=s[s.grp=='KO']['val'].mean(); s['n']=s['val']/base; s['lab']=s['n']*s[iso]/100.0
        x=s[s.grp=='K27M']; y=s[s.grp=='KO']
        assert x[iso].notna().sum()==5 and y[iso].notna().sum()==5
        rows.append(dict(met=met,iso=iso,label=lab,sub=sub,den=DEN,
            totK=x['n'].mean(),totKsem=x['n'].sem(),totO=y['n'].mean(),totOsem=y['n'].sem(),
            p_tot=stats.ttest_ind(x['n'],y['n'],equal_var=False).pvalue,
            labK=x['lab'].mean(),labO=y['lab'].mean(),
            p_lab=stats.ttest_ind(x['lab'],y['lab'],equal_var=False).pvalue,
            fracK=x[iso].mean(),fracKsem=x[iso].sem(),fracO=y[iso].mean(),fracOsem=y[iso].sem(),
            p_frac=stats.ttest_ind(x[iso],y[iso],equal_var=False).pvalue,
            totKpts=list(x['n'].values),totOpts=list(y['n'].values),
            fracKpts=list(x[iso].values),fracOpts=list(y[iso].values)))
    R=pd.DataFrame(rows); pd.set_option('display.width',330)
    print(f'=== denominator = {DEN}   (pool scaled so KO = 1.00)')
    print(R[['label','totK','p_tot','fracK','fracO','p_frac']].to_string(index=False,float_format=lambda x:f'{x:9.4f}'))
    print()
    if DEN=='tot10':
        R.drop(columns=[c for c in R.columns if c.endswith('pts')]).to_csv('dmko_nodes.csv',index=False)
        json.dump(rows,open('dmko_nodes.json','w'),default=float)
