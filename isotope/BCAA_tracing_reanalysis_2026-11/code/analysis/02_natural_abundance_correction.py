import pandas as pd, numpy as np
from scipy.optimize import nnls
A=pd.read_csv('auc_all.csv'); E=pd.read_csv('enr_all.csv')
MC=sorted([c for c in A.columns if c.startswith('M') and c[1:].isdigit()],key=lambda c:int(c[1:]))

rows=[]
for (b,l,m),g in A.groupby(['batch','line','met']):
    sub=g[MC].astype(float)
    use=[c for c in MC if sub[c].notna().any()]
    n=len(use)
    # reference: unlabeled from same batch, same line if available else same batch
    ref=A[(A.batch==b)&(A.met==m)&(A.tracer=='unlabel')]
    if len(ref[ref.line==l]): ref=ref[ref.line==l]
    if not len(ref): continue
    R=np.nan_to_num(ref[use].astype(float).values); R=R/R.sum(1,keepdims=True); r=R.mean(0)
    M=np.zeros((n,n))
    for k in range(n): M[k:,k]=r[:n-k]
    for _,row in g.iterrows():
        o=np.nan_to_num(row[use].astype(float).values)
        tot=o.sum()
        if tot<=0: continue
        x,_=nnls(M,o/tot); 
        if x.sum()<=0: continue
        x=x/x.sum()*100
        d={k:row[k] for k in ['batch','line','geno','cond','tracer','sample','met']}
        d['total_auc']=tot
        for k,c in enumerate(use): d[c]=x[k]
        rows.append(d)
C=pd.DataFrame(rows)
C.to_csv('mid_corrected_all.csv',index=False)
print(C.shape)

# ---- agreement with supplied enrichment
key=['batch','line','cond','tracer','sample','met']
me=C.melt(id_vars=key,value_vars=MC,var_name='iso',value_name='mine')
th=E.melt(id_vars=['batch','line','cond','tracer','sample','met'],value_vars=MC,var_name='iso',value_name='theirs')
mg=me.merge(th,on=key+['iso']).dropna()
mg=mg[mg.iso!='M0']
print('\n=== agreement mine vs supplied enrichment (M1+, all species)')
print('n =',len(mg),' Pearson r =',round(mg.mine.corr(mg.theirs),4))
for b,g in mg.groupby('batch'):
    print(f'  {b}: n={len(g)} r={g.mine.corr(g.theirs):.4f}  median|diff|={np.median(abs(g.mine-g.theirs)):.3f} pp  max|diff|={abs(g.mine-g.theirs).max():.2f}')
big=mg[abs(mg.mine-mg.theirs)>4]
print('\n  discrepancies >4 pp:',len(big))
print(big.groupby(['batch','met','iso']).size().sort_values(ascending=False).head(12).to_string())
