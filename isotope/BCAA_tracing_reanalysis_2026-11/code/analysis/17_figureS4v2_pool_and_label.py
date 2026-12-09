# 17_figureS4v2_pool_and_label.py
# Figure S4 version 2. Pool height = metabolite / total CoA, rescaled so shNT = 1.00;
# shaded sub-bar = that normalised pool x the natural-abundance-corrected skeleton isotopologue.
# Join key is the numeric Sample # ('sid'), not the BK id.
# Needs: shbcat1_abundances.csv (script 16), mid_corrected_all.csv (script 02), stacked_both_norm.csv (09b)
# Outputs: s4v2_nodes.csv, s4v2_bars.json
# Nov 2026: acetyl-CoA M+2 added to the isoleucine and leucine branches (not valine, which
# produces no acetyl unit). Acetyl-CoA branches off mid-pathway, so it carries no inbound arrow.
import pandas as pd, numpy as np, json
from scipy import stats
K=pd.read_csv('shbcat1_abundances.csv')
C=pd.read_csv('mid_corrected_all.csv',dtype={'batch':str})
C=C[(C.batch=='240911')&(C.line=='DIPG13')].copy()
MC=[f'M{i}' for i in range(9)]
NODES=[('Isoleucine-C13','Valeryl-CoA','M5','C5-acyl-CoA','M+5  2-methylbutyryl'),
       ('Isoleucine-C13','Propionyl-CoA','M3','Propionyl-CoA','M+3'),
       ('Isoleucine-C13','Succinyl-CoA','M3','Succinyl-CoA','M+3'),
       ('Isoleucine-C13','3HMG-CoA','M2','HMG-CoA cytosolic','M+2'),
       ('Isoleucine-C13','Acetyl-CoA','M2','Acetyl-CoA','M+2  from ACAT1'),
       ('Valine-C13','Butyryl-CoA','M4','C4-acyl-CoA','M+4  isobutyryl'),
       ('Valine-C13','Propionyl-CoA','M3','Propionyl-CoA','M+3'),
       ('Valine-C13','Succinyl-CoA','M3','Succinyl-CoA','M+3'),
       ('Leucine-C13','Valeryl-CoA','M5','C5-acyl-CoA','M+5  isovaleryl'),
       ('Leucine-C13','3HB-CoA','M3','3HB-CoA','M+3  via acetoacetate'),
       ('Leucine-C13','3HMG-CoA','M2','HMG-CoA cytosolic','M+2'),
       ('Leucine-C13','Acetyl-CoA','M2','Acetyl-CoA','M+2  from HMGCL')]
rows=[]
for tr,met,iso,lab,sub in NODES:
    s=K[K.tracer==tr].copy()
    s['val']=s[met]/s['totalCoA']          # share of the CoA pool
    s=s.merge(C[(C.tracer==tr)&(C.met==met)][['sample']+MC].rename(columns={'sample':'sid'}),on='sid',how='left')
    base=s[s.cond=='K27M-shNT']['val'].mean()
    s['n']=s['val']/base
    s['lab']=s['n']*s[iso]/100.0
    x=s[s.cond=='K27M-shNT']; y=s[s.cond=='K27M-shBCAT1']
    rows.append(dict(tracer=tr[:3],met=met,iso=iso,label=lab,sub=sub,
        totNT=x['n'].mean(),totNTsem=x['n'].sem(),totKD=y['n'].mean(),totKDsem=y['n'].sem(),
        p_tot=stats.ttest_ind(x['n'],y['n'],equal_var=False).pvalue,
        labNT=x['lab'].mean(),labNTsem=x['lab'].sem(),labKD=y['lab'].mean(),labKDsem=y['lab'].sem(),
        p_lab=stats.ttest_ind(x['lab'],y['lab'],equal_var=False).pvalue,
        fracNT=x[iso].mean(),fracKD=y[iso].mean(),
        p_frac=stats.ttest_ind(x[iso].dropna(),y[iso].dropna(),equal_var=False).pvalue,
        totNTpts=list(x['n'].values),totKDpts=list(y['n'].values)))
R=pd.DataFrame(rows)
pd.set_option('display.width',330)
print('=== Fig S4 v2: pool normalised to TOTAL CoA, then scaled so shNT = 1.00')
print(R[['tracer','label','iso','totKD','p_tot','labNT','labKD','p_lab','fracNT','fracKD','p_frac']].to_string(index=False,float_format=lambda x:f'{x:9.4f}'))
R.drop(columns=['totNTpts','totKDpts']).to_csv('s4v2_nodes.csv',index=False)
json.dump(rows,open('s4v2_bars.json','w'),default=float)
print()
old=pd.read_csv('stacked_both_norm.csv')
print('=== what changed vs the original Fig S4 (raw) and vs the CoASH-only version')
o1=old[old['mode']=='raw'].set_index(['tracer','met'])['totKD']
o2=old[old['mode']=='CoASH-normalised'].set_index(['tracer','met'])['totKD']
for _,r in R.iterrows():
    k=(r['tracer'],r['met'])
    a=o1.get(k,np.nan); b=o2.get(k,np.nan)
    print(f"  {r['tracer']} {r['met']:14s} raw {a:6.3f}   ÷CoASH {b:6.3f}   ÷totalCoA {r['totKD']:6.3f}")
