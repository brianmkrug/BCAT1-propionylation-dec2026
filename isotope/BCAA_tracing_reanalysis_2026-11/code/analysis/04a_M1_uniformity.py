import pandas as pd, numpy as np
C=pd.read_csv('mid_corrected_all.csv',dtype={'batch':str})
GOOD=['3HMG-CoA','Acetyl-CoA','Butyryl-CoA','Glutaryl-CoA','Malonyl-CoA','Propionyl-CoA','Succinyl-CoA','Valeryl-CoA']
C=C[C.met.isin(GOOD)]
pd.set_option('display.width',280)
print('=== M+1 across species, by batch/line/geno/tracer  (uniform M+1 = not a carbon route)')
for (b,l,g,t),gr in C.groupby(['batch','line','geno','tracer']):
    if t=='unlabel': 
        v=gr.groupby('met').M1.mean()
        print(f'{b} {l:7s} {g:5s} {t:15s} mean={v.mean():5.2f} sd={v.std():4.2f}  [NOISE CONTROL]')
        continue
for (b,l,c,t),gr in C.groupby(['batch','line','cond','tracer']):
    v=gr.groupby('met').M1.mean()
    # exclude valeryl in 240312 (noisy)
    v2=v.drop('Valeryl-CoA') if (b=='240312' and 'Valeryl-CoA' in v.index) else v
    tag='' if t!='unlabel' else '   [NOISE CONTROL]'
    print(f'{b} {l:7s} {c:13s} {t:15s} M1 mean={v2.mean():5.2f} sd={v2.std():4.2f} CV={v2.std()/max(v2.mean(),1e-9):4.2f} range {v2.min():4.1f}-{v2.max():4.1f}{tag}')

print('\n=== M+1 in species that CANNOT receive one carbon from the tracer (propionyl for Leu; glutaryl always)')
for (b,l,c,t),gr in C.groupby(['batch','line','cond','tracer']):
    p=gr.groupby('met')[['M1']].mean()
    def gv(m): return p.loc[m,'M1'] if m in p.index else np.nan
    print(f'{b} {l:7s} {c:13s} {t:15s} propionylM1={gv("Propionyl-CoA"):5.2f} glutarylM1={gv("Glutaryl-CoA"):5.2f} malonylM1={gv("Malonyl-CoA"):5.2f} succinylM1={gv("Succinyl-CoA"):5.2f} acetylM1={gv("Acetyl-CoA"):5.2f}')
