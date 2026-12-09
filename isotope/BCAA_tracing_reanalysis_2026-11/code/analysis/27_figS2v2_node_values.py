# 27_figS2v2_node_values.py
# Per-replicate values for every node of Fig S2 v2 panel b, with SEM and Welch p.
# The isoleucine C5 node is taken from the LAB-supplied enrichment block (enr_all.csv) because
# the 240312 valeryl NNLS correction is unreliable; every other node is the NNLS re-derivation.
# Noise ceilings are taken per batch from noise_ceiling.json (script 03).
# Includes a check against the 44 hard-coded means in the original figS2 script (all reproduce).
# Needs: mid_corrected_all.csv (02), enr_all.csv (01), noise_ceiling.json (03)
# Outputs: nodes16.json  (exported as data/derived/figS2v2_nodes.json)
import pandas as pd, numpy as np, json
from scipy import stats
C=pd.read_csv('mid_corrected_all.csv',dtype={'batch':str})
E=pd.read_csv('enr_all.csv',dtype={'batch':str})
def grab(src,batch,tracer,met,iso,line,geno):
    s=src[(src.batch==batch)&(src.tracer==tracer)&(src.met==met)&(src.line==line)]
    g=s[s.cond==geno] if 'cond' in s else s
    g=g[g.cond==geno]
    v=pd.to_numeric(g[iso],errors='coerce').dropna().values
    return [float(x) for x in v]
LANES=[
 ('Isoleucine','ile','240312','Isoleucine-C13',[
   ('C5-acyl-CoA','M+5','Valeryl-CoA','M5','lab','ACAT1',False),
   ('Propionyl-CoA','M+3','Propionyl-CoA','M3','nnls','PCC · MMUT',False),
   ('Succinyl-CoA','M+3','Succinyl-CoA','M3','nnls','ACLY · HMGCS1',True),
   ('HMG-CoA','M+2','3HMG-CoA','M2','nnls',None,False),
   ('Acetyl-CoA','M+2 · from ACAT1','Acetyl-CoA','M2','nnls',None,False)]),
 ('Valine','val','240312','Valine-C13',[
   ('C4-acyl-CoA','M+4','Butyryl-CoA','M4','nnls','ACAD8 · HIBADH',False),
   ('MMSA','not measured',None,None,None,'ALDH6A1',False),
   ('Propionyl-CoA','M+3','Propionyl-CoA','M3','nnls','PCC · MMUT',False),
   ('Succinyl-CoA','M+3','Succinyl-CoA','M3','nnls',None,False),
   ('Acetyl-CoA','not produced from valine',None,None,None,None,False)]),
 ('Leucine','leu','240911','Leucine-C13',[
   ('C5-acyl-CoA','M+5','Valeryl-CoA','M5','nnls','IVD · MCC · AUH',False),
   ('HMG-CoA mito','M+5','3HMG-CoA','M5','nnls','HMGCL',False),
   ('3HB-CoA','M+3','3HB-CoA','M3','nnls','ACLY · HMGCS1',True),
   ('HMG-CoA cyt','M+2','3HMG-CoA','M2','nnls',None,False),
   ('Acetyl-CoA','M+2 · from HMGCL','Acetyl-CoA','M2','nnls',None,False)]),
]
NF=json.load(open('noise_ceiling.json'))   # per batch: '<batch>|<species>' 
outL=[]
for lane,tr,batch,tracer,nodes in LANES:
    nl=[]
    for title,iso_lab,met,iso,src,enz,dash in nodes:
        if met is None:
            nl.append(dict(title=title,iso=iso_lab,none=True,enz=enz,dash=dash)); continue
        S=E if src=='lab' else C
        d={}
        for line in ['DIPG13','BT245']:
            for geno in ['K27M','KO']:
                d[f'{line}_{geno}']=grab(S,batch,tracer,met,iso,line,geno)
        rec=dict(title=title,iso=iso_lab,met=met,src=src,enz=enz,dash=dash,noise=NF.get(f'{batch}|{met}'),groups={})
        for line in ['DIPG13','BT245']:
            a=np.array(d[f'{line}_K27M']); b=np.array(d[f'{line}_KO'])
            p=float(stats.ttest_ind(a,b,equal_var=False).pvalue) if len(a)>1 and len(b)>1 and (a.std()+b.std())>0 else float('nan')
            rec['groups'][line]=dict(
                k=dict(m=float(a.mean()),sem=float(a.std(ddof=1)/len(a)**.5),pts=[float(x) for x in a],n=len(a)),
                o=dict(m=float(b.mean()),sem=float(b.std(ddof=1)/len(b)**.5),pts=[float(x) for x in b],n=len(b)),
                p=p)
        nl.append(rec)
    outL.append(dict(lane=lane,tr=tr,batch=batch,nodes=nl))
json.dump(outL,open('nodes16.json','w'))
# ---- verify against the hard-coded values in the original figure
OLD={('Isoleucine','C5-acyl-CoA'):(33.3,29.0,43.6,37.9),('Isoleucine','Propionyl-CoA'):(21.4,14.6,26.7,11.8),
 ('Isoleucine','Succinyl-CoA'):(3.34,0.98,6.99,1.23),('Isoleucine','HMG-CoA'):(2.06,0.08,1.36,1.93),
 ('Valine','C4-acyl-CoA'):(7.46,16.64,1.19,1.27),('Valine','Propionyl-CoA'):(0.06,0.77,0.19,0.0),
 ('Valine','Succinyl-CoA'):(0.01,0.05,0.0,0.0),
 ('Leucine','C5-acyl-CoA'):(27.1,32.5,7.9,11.0),('Leucine','HMG-CoA mito'):(0.02,0.02,0.38,0.0),
 ('Leucine','3HB-CoA'):(1.88,0.21,0.96,0.47),('Leucine','HMG-CoA cyt'):(3.25,1.68,2.98,2.38)}
print(f"{'lane':11s} {'node':15s} {'DIPG K / old':>16s} {'DIPG KO / old':>16s} {'BT K / old':>16s} {'BT KO / old':>16s}  n")
bad=0
for L in outL:
    for n in L['nodes']:
        if n.get('none'): continue
        key=(L['lane'],n['title'])
        new=(n['groups']['DIPG13']['k']['m'],n['groups']['DIPG13']['o']['m'],
             n['groups']['BT245']['k']['m'],n['groups']['BT245']['o']['m'])
        old=OLD.get(key)
        ns=[n['groups'][l][g]['n'] for l in ['DIPG13','BT245'] for g in ['k','o']]
        flag=''
        if old:
            if max(abs(a-b) for a,b in zip(new,old))>0.06: flag='  <-- MISMATCH'; bad+=1
            cells=''.join(f" {v:7.2f}/{o:7.2f}" for v,o in zip(new,old))
        else:
            cells=''.join(f" {v:7.3f}/{'   new':>7s}" for v in new)
        print(f"{L['lane']:11s} {n['title']:15s}"+cells+f"  {ns}{flag}")
print('\nmismatches:',bad)
