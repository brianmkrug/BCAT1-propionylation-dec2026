import json
B='/tmp/claude-0/-home-claude/382ff8bb-5525-59d4-8fe7-f7f58739e6ab/scratchpad/snyder/'
D=json.load(open(B+'dm_bars.json')); N=json.load(open(B+'dm_nodes.json')); CM=json.load(open(B+'dm_cmp.json'))
import csv
K=list(csv.DictReader(open(B+'dm_abundances.csv')))
def esc(s): return str(s).replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')
def ps(p): return f'{p:.3f}' if p>=0.001 else f'{p:.1e}'.replace('e-0','e−').replace('e-','e−')
out=[]
SPEC=['Acetyl-CoA','3HMG-CoA','Succinyl-CoA','Butyryl-CoA','CoASH','Glutaryl-CoA','Malonyl-CoA','Propionyl-CoA','3HB-CoA']
ACYL=[s for s in SPEC if s!='CoASH']
sc=[r for r in K if r['grp']=='SC']; dm=[r for r in K if r['grp']=='DM']
tot=lambda r: float(r['totalCoA'])
# ---------- BAND 1 ----------
import statistics as st
out.append('<rect x="0" y="56" width="1180" height="184" rx="4" class="band"/>')
out.append('<text x="16" y="42" class="sec">Loading, and the denominator<tspan class="secsub" dx="10">DIPGXIII K27M · [U-¹³C₆]isoleucine · batch 240911 · n = 5 v 5</tspan></text>')
def panel(x0,yb,BH,ttl,sub,f,fmt,pval,ratio):
    va=[f(r) for r in sc]; vb=[f(r) for r in dm]
    top=max(va+vb)*1.22; S=BH/top
    out.append(f'<text x="{x0-14}" y="{yb-BH-34}" class="ctxl">{ttl}</text>')
    out.append(f'<text x="{x0-14}" y="{yb-BH-21}" class="ctxl2">{sub}</text>')
    out.append(f'<line x1="{x0-14}" y1="{yb}" x2="{x0+106}" y2="{yb}" class="axis"/>')
    out.append(f'<line x1="{x0-14}" y1="{yb-BH-6}" x2="{x0-14}" y2="{yb}" class="axis"/>')
    out.append(f'<text x="{x0-17}" y="{yb-BH}" class="ytick">{top:{fmt}}</text>')
    out.append(f'<text x="{x0-17}" y="{yb+3}" class="ytick">0</text>')
    for dx,vals,kind,nm in [(0,va,'k','stem cell'),(70,vb,'o','differentiated')]:
        m=sum(vals)/len(vals); h=m*S; sem=st.stdev(vals)/len(vals)**.5; e=sem*S
        out.append(f'<rect x="{x0+dx}" y="{yb-h:.1f}" width="28" height="{h:.1f}" class="bar {kind}"/>')
        out.append(f'<line x1="{x0+dx+14}" y1="{yb-h-e:.1f}" x2="{x0+dx+14}" y2="{yb-h+min(e,h):.1f}" class="ebar"/>')
        out.append(f'<line x1="{x0+dx+10}" y1="{yb-h-e:.1f}" x2="{x0+dx+18}" y2="{yb-h-e:.1f}" class="ebar"/>')
        for j,v in enumerate(vals):
            out.append(f'<circle cx="{x0+dx+14+(j-2)*4.2:.1f}" cy="{yb-v*S:.1f}" r="1.9" class="dot {kind}"/>')
        ytm=min([yb-h-e]+[yb-v*S for v in vals])
        out.append(f'<text x="{x0+dx+14}" y="{ytm-7:.1f}" class="bval">{m:{fmt}}</text>')
        out.append(f'<text x="{x0+dx+14}" y="{yb+12}" class="xlab">{nm}</text>')
    out.append(f'<text x="{x0+49}" y="{yb+28}" class="fc dn">×{ratio:.3f}</text>')
    out.append(f'<text x="{x0+49}" y="{yb+39}" class="pv">p {ps(pval)}</text>')
ta=[tot(r) for r in sc]; tb=[tot(r) for r in dm]
ca=[float(r['CoASH'])/tot(r)*100 for r in sc]; cb=[float(r['CoASH'])/tot(r)*100 for r in dm]
panel(106,190,86,'Total CoA pool','raw summed peak area · ×10⁶ AUC',lambda r: tot(r)/1e6,'.0f',1.54e-4,
      (sum(tb)/len(tb))/(sum(ta)/len(ta)))
panel(402,190,86,'Free CoASH as % of total CoA','is CoASH a fair reference here?',lambda r: float(r['CoASH'])/tot(r)*100,'.1f',0.0002,
      (sum(cb)/len(cb))/(sum(ca)/len(ca)))
out.append('<line x1="700" y1="70" x2="700" y2="222" class="callrule ile"/>')
out.append('<text x="716" y="84" class="callt">Total CoA falls 7.4-fold on differentiation</text>')
for k,t in enumerate(['Far beyond the 3.3-fold seen with shBCAT1. Differentiated cells are',
  'fewer and far less proliferative, so raw peak areas in this contrast',
  'carry essentially no biological information.',
  '',
  'Free CoASH again drifts as a share of the pool (4.64% \u2192 3.75%,',
  'p = 2 × 10⁻⁴), so it is not a safe denominator here either — total CoA',
  'is. Adding the valeryl channel moves the loading ratio 0.136 \u2192 0.144',
  'and shifts no species\u2019 log₂ fold change by more than 0.09.']):
    if t: out.append(f'<text x="716" y="{102+k*16}" class="callb">{esc(t)}</text>')
# ---------- BAND 2 ----------
PW=124; BW=20; GAP=11; X0=62; yb=452; BH=100
ORDER=['Acetyl-CoA','3HMG-CoA','Butyryl-CoA','CoASH','Succinyl-CoA','Glutaryl-CoA','Malonyl-CoA','Propionyl-CoA','3HB-CoA']
out.append('<rect x="0" y="306" width="1180" height="190" rx="4" class="band"/>')
out.append('<text x="16" y="296" class="sec">All nine species, normalised to total CoA<tspan class="secsub" dx="10">% of the CoA pool · stem-cell shNT vs differentiation medium · dots are the 5 replicates</tspan></text>')
def rec(m): return next(r for r in D if r['met']==m)
for i,m in enumerate(ORDER):
    x=X0+i*PW; r=rec(m)
    out.append(f'<text x="{x+(BW*2+GAP)/2}" y="328" class="mt">{esc(m.replace("-CoA",""))}</text>')
    A,As,Bv,Bs=r['nrmSC'],r['nrmSCsem'],r['nrmDM'],r['nrmDMsem']
    pA,pB=r['nrmSCpts'],r['nrmDMpts']; p=r['nrm_p']
    top=max(max(pA),max(pB),A+As,Bv+Bs)*1.22; S=BH/top
    out.append(f'<line x1="{x-5}" y1="{yb}" x2="{x+BW*2+GAP+8}" y2="{yb}" class="axis"/>')
    out.append(f'<line x1="{x-5}" y1="{yb-BH-10}" x2="{x-5}" y2="{yb}" class="axis"/>')
    out.append(f'<text x="{x-8}" y="{yb-BH-4}" class="ytick">{top:.1f}</text>')
    out.append(f'<text x="{x-8}" y="{yb+3}" class="ytick">0</text>')
    for dx,mv,sem,pts,kind,nm in [(0,A,As,pA,'k','SC'),(BW+GAP,Bv,Bs,pB,'o','DM')]:
        bx=x+dx; h=mv*S; e=sem*S
        out.append(f'<rect x="{bx}" y="{yb-h:.1f}" width="{BW}" height="{h:.1f}" class="bar {kind}"/>')
        out.append(f'<line x1="{bx+BW/2}" y1="{yb-h-e:.1f}" x2="{bx+BW/2}" y2="{yb-h+min(e,h):.1f}" class="ebar"/>')
        out.append(f'<line x1="{bx+BW/2-3.5}" y1="{yb-h-e:.1f}" x2="{bx+BW/2+3.5}" y2="{yb-h-e:.1f}" class="ebar"/>')
        for j,v in enumerate(pts):
            out.append(f'<circle cx="{bx+BW/2+(j-2)*3.9:.1f}" cy="{yb-v*S:.1f}" r="1.8" class="dot {kind}"/>')
        out.append(f'<text x="{bx+BW/2}" y="{yb+12}" class="xlab">{nm}</text>')
    fc=r['nrm_log2FC']
    cls='fc up' if (p<0.05 and fc>0) else ('fc dn' if (p<0.05 and fc<0) else 'fc ns')
    out.append(f'<text x="{x+(BW*2+GAP)/2}" y="{yb+26}" class="{cls}">{fc:+.2f}</text>')
    out.append(f'<text x="{x+(BW*2+GAP)/2}" y="{yb+36}" class="pv">p = {ps(p)}</text>')
# ---------- BAND 3: two routes to losing BCAT1 ----------
TOP=552; ROW=24; AX0=350; AXW=700
out.append(f'<rect x="0" y="{TOP-18}" width="1180" height="{9*ROW+62}" rx="4" class="band"/>')
out.append(f'<text x="16" y="{TOP-28}" class="sec">Two routes to losing BCAT1 give different pools<tspan class="secsub" dx="10">log₂ fold change of each share against the SAME shNT isoleucine arm · 5 v 5 each</tspan></text>')
LO,HI=-1.6,2.0
def sx(v): return AX0+(v-LO)/(HI-LO)*AXW
rows=sorted(CM,key=lambda r:r['dm'])
out.append(f'<line x1="{sx(0)}" y1="{TOP-4}" x2="{sx(0)}" y2="{TOP+9*ROW-6}" class="zero"/>')
for t in [-1.5,-1,-0.5,0,0.5,1,1.5,2]:
    out.append(f'<line x1="{sx(t)}" y1="{TOP-4}" x2="{sx(t)}" y2="{TOP+9*ROW-6}" class="grid"/>')
    out.append(f'<text x="{sx(t)}" y="{TOP+9*ROW+10}" class="dbtick">{t:+.1f}</text>')
out.append(f'<text x="{sx(0.2)}" y="{TOP+9*ROW+24}" class="dbaxis">log₂ fold change of share vs stem-cell shNT</text>')
for j,r in enumerate(rows):
    yy=TOP+10+j*ROW
    out.append(f'<text x="{AX0-30}" y="{yy+3}" class="dblab">{esc(r["met"].replace("-CoA",""))}</text>')
    opp = (r['kd']*r['dm']<0) and (r['kd_p']<0.05 or r['dm_p']<0.05)
    out.append(f'<line x1="{sx(r["kd"])}" y1="{yy}" x2="{sx(r["dm"])}" y2="{yy}" class="{"dbline flip" if opp else "dbline"}"/>')
    out.append(f'<circle cx="{sx(r["kd"]):.1f}" cy="{yy}" r="5.2" class="tdot t-val{" sig" if r["kd_p"]<0.05 else ""}"/>')
    out.append(f'<text x="{sx(r["kd"]):.1f}" y="{yy+2.8}" class="tdotl{" sig" if r["kd_p"]<0.05 else ""}">K</text>')
    out.append(f'<circle cx="{sx(r["dm"]):.1f}" cy="{yy}" r="5.2" class="tdot t-leu{" sig" if r["dm_p"]<0.05 else ""}"/>')
    out.append(f'<text x="{sx(r["dm"]):.1f}" y="{yy+2.8}" class="tdotl{" sig" if r["dm_p"]<0.05 else ""}">D</text>')
    if opp: out.append(f'<text x="{AX0+AXW+14}" y="{yy+3}" class="tag warn">opposite</text>')
    out.append(f'<text x="{AX0-190}" y="{yy+3}" class="dbnum">{r["kd"]:+.2f}</text>')
    out.append(f'<text x="{AX0-120}" y="{yy+3}" class="dbnum">{r["dm"]:+.2f}</text>')
out.append(f'<text x="{AX0-190}" y="{TOP-4}" class="colh">K  shBCAT1</text>')
out.append(f'<text x="{AX0-120}" y="{TOP-4}" class="colh">D  diff.</text>')
H=TOP+9*ROW+44
open('svg12.txt','w').write(f'<svg viewBox="0 0 1180 {H}" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Stem cell versus differentiation CoA pool composition">\n'+'\n'.join(out)+'\n</svg>')
print('svg12 ok',H)
