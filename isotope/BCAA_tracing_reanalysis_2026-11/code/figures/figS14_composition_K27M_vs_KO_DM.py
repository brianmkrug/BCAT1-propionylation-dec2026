import json, csv, statistics as st
B='/tmp/claude-0/-home-claude/382ff8bb-5525-59d4-8fe7-f7f58739e6ab/scratchpad/snyder/'
D=json.load(open(B+'dmko_bars10.json')); L=json.load(open(B+'dmko_loading.json'))
K=list(csv.DictReader(open(B+'dmko_abundances.csv')))
def esc(s): return str(s).replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')
def ps(p): return f'{p:.3f}' if p>=0.001 else f'{p:.1e}'.replace('e-0','e−').replace('e-','e−')
out=[]
kk=[r for r in K if r['grp']=='K27M']; oo=[r for r in K if r['grp']=='KO']
t10=lambda r: float(r['totalCoA'])+float(r['Valeryl-CoA'])
# ---------- BAND 1 ----------
out.append('<rect x="0" y="56" width="1180" height="184" rx="4" class="band"/>')
out.append('<text x="16" y="42" class="sec">Loading is matched — but one channel is not<tspan class="secsub" dx="10">DIPGXIII, differentiation medium, K27M vs KO · [U-¹³C₆]isoleucine · batch 240911 · n = 5 v 5</tspan></text>')
def panel(x0,yb,BH,ttl,sub,f,fmt,pval,ratio,good,tag):
    va=[f(r) for r in kk]; vb=[f(r) for r in oo]
    top=max(va+vb)*1.22; S=BH/top
    out.append(f'<text x="{x0-14}" y="{yb-BH-34}" class="ctxl">{ttl}</text>')
    out.append(f'<text x="{x0-14}" y="{yb-BH-21}" class="ctxl2">{sub}</text>')
    out.append(f'<line x1="{x0-14}" y1="{yb}" x2="{x0+96}" y2="{yb}" class="axis"/>')
    out.append(f'<line x1="{x0-14}" y1="{yb-BH-6}" x2="{x0-14}" y2="{yb}" class="axis"/>')
    out.append(f'<text x="{x0-17}" y="{yb-BH}" class="ytick">{top:{fmt}}</text>')
    out.append(f'<text x="{x0-17}" y="{yb+3}" class="ytick">0</text>')
    for dx,vals,kind,nm in [(0,va,'k','K27M'),(62,vb,'o','KO')]:
        m=sum(vals)/len(vals); h=m*S; e=(st.stdev(vals)/len(vals)**.5)*S
        out.append(f'<rect x="{x0+dx}" y="{yb-h:.1f}" width="28" height="{h:.1f}" class="bar {kind}"/>')
        out.append(f'<line x1="{x0+dx+14}" y1="{yb-h-e:.1f}" x2="{x0+dx+14}" y2="{yb-h+min(e,h):.1f}" class="ebar"/>')
        out.append(f'<line x1="{x0+dx+10}" y1="{yb-h-e:.1f}" x2="{x0+dx+18}" y2="{yb-h-e:.1f}" class="ebar"/>')
        for j,v in enumerate(vals):
            out.append(f'<circle cx="{x0+dx+14+(j-2)*4.2:.1f}" cy="{yb-v*S:.1f}" r="1.9" class="dot {kind}"/>')
        ytm=min([yb-h-e]+[yb-v*S for v in vals])
        out.append(f'<text x="{x0+dx+14}" y="{ytm-7:.1f}" class="bval">{m:{fmt}}</text>')
        out.append(f'<text x="{x0+dx+14}" y="{yb+12}" class="xlab">{nm}</text>')
    out.append(f'<text x="{x0+45}" y="{yb+28}" class="fc {"ns" if good else "dn"}">×{ratio:.3f}</text>')
    out.append(f'<text x="{x0+45}" y="{yb+39}" class="pv">p {ps(pval)}</text>')
    out.append(f'<text x="{x0+45}" y="{yb+51}" class="tag {"ok" if good else "warn"}">{tag}</text>')
tk=[t10(r) for r in kk]; to=[t10(r) for r in oo]
ck=[float(r['CoASH'])/t10(r)*100 for r in kk]; co=[float(r['CoASH'])/t10(r)*100 for r in oo]
vk=[float(r['Valeryl-CoA'])/t10(r)*100 for r in kk]; vo=[float(r['Valeryl-CoA'])/t10(r)*100 for r in oo]
panel(96,186,84,'Total CoA pool','all ten channels · ×10⁶ AUC',lambda r:t10(r)/1e6,'.1f',L['tot10p'],L['tot10ratio'],True,'matched')
panel(344,186,84,'Free CoASH as % of pool','is CoASH a fair reference?',lambda r:float(r['CoASH'])/t10(r)*100,'.2f',L['coashp'],L['coashratio'],False,'no — 1.4× apart')
panel(592,186,84,'Valeryl (C5) as % of pool','one channel holds 40% of the KO pool',lambda r:float(r['Valeryl-CoA'])/t10(r)*100,'.1f',L['valp'],L['valratio'],False,'3.1× apart')
out.append('<line x1="800" y1="70" x2="800" y2="224" class="callrule ile"/>')
out.append('<text x="816" y="84" class="callt">Here the denominator finally matters</text>')
for k,t in enumerate(['Loading is matched at last — total CoA ×1.19, p = 0.29 — so this is',
  'the one contrast in the series where raw values are interpretable.',
  '',
  'But the C5 channel holds 12.9% of the K27M pool and 39.6% of the KO',
  'pool (×3.07, p = 2 × 10⁻⁵). The nine-channel convention drops it, and',
  'with it two-fifths of the KO pool, inflating every other KO share.',
  'These panels therefore use the TEN-channel denominator.',
  '',
  'Free CoASH is not a fair reference either: 3.27% vs 2.27% of the ten-',
  'channel pool (p = 3 × 10⁻⁵). It only looks constant (3.75% vs 3.77%,',
  'p = 0.94) when the C5 channel is excluded — an artefact of the',
  'exclusion, not evidence that CoASH is stable.']):
    if t: out.append(f'<text x="816" y="{102+k*15}" class="callb">{esc(t)}</text>')
# ---------- BAND 2 ----------
ORDER=['Acetyl-CoA','3HMG-CoA','Valeryl-CoA','Butyryl-CoA','Succinyl-CoA','CoASH','Propionyl-CoA','Glutaryl-CoA','Malonyl-CoA','3HB-CoA']
PW=116; BW=19; GAP=10; X0=58; yb=452; BH=100
out.append('<rect x="0" y="306" width="1180" height="190" rx="4" class="band"/>')
out.append('<text x="16" y="296" class="sec">All ten channels, % of the total CoA pool<tspan class="secsub" dx="10">K27M vs KO, both in differentiation medium · dots are the 5 replicates</tspan></text>')
def rec(m): return next(r for r in D if r['met']==m)
for i,m in enumerate(ORDER):
    x=X0+i*PW; r=rec(m)
    out.append(f'<text x="{x+(BW*2+GAP)/2}" y="328" class="mt">{esc(m.replace("-CoA","") if m!="Valeryl-CoA" else "C5 (valeryl)")}</text>')
    A,As,Bv,Bs=r['nrmK'],r['nrmKsem'],r['nrmO'],r['nrmOsem']
    pA,pB=r['nrmKpts'],r['nrmOpts']; p=r['nrm_p']
    top=max(max(pA),max(pB),A+As,Bv+Bs)*1.22; S=BH/top
    out.append(f'<line x1="{x-5}" y1="{yb}" x2="{x+BW*2+GAP+7}" y2="{yb}" class="axis"/>')
    out.append(f'<line x1="{x-5}" y1="{yb-BH-10}" x2="{x-5}" y2="{yb}" class="axis"/>')
    out.append(f'<text x="{x-8}" y="{yb-BH-4}" class="ytick">{top:.1f}</text>')
    out.append(f'<text x="{x-8}" y="{yb+3}" class="ytick">0</text>')
    for dx,mv,sem,pts,kind,nm in [(0,A,As,pA,'k','K27M'),(BW+GAP,Bv,Bs,pB,'o','KO')]:
        bx=x+dx; h=mv*S; e=sem*S
        out.append(f'<rect x="{bx}" y="{yb-h:.1f}" width="{BW}" height="{h:.1f}" class="bar {kind}"/>')
        out.append(f'<line x1="{bx+BW/2}" y1="{yb-h-e:.1f}" x2="{bx+BW/2}" y2="{yb-h+min(e,h):.1f}" class="ebar"/>')
        out.append(f'<line x1="{bx+BW/2-3.5}" y1="{yb-h-e:.1f}" x2="{bx+BW/2+3.5}" y2="{yb-h-e:.1f}" class="ebar"/>')
        for j,v in enumerate(pts):
            out.append(f'<circle cx="{bx+BW/2+(j-2)*3.6:.1f}" cy="{yb-v*S:.1f}" r="1.7" class="dot {kind}"/>')
        out.append(f'<text x="{bx+BW/2}" y="{yb+12}" class="xlab">{nm}</text>')
    fc=r['nrm_log2FC']
    cls='fc up' if (p<0.05 and fc>0) else ('fc dn' if (p<0.05 and fc<0) else 'fc ns')
    out.append(f'<text x="{x+(BW*2+GAP)/2}" y="{yb+26}" class="{cls}">{fc:+.2f}</text>')
    out.append(f'<text x="{x+(BW*2+GAP)/2}" y="{yb+36}" class="pv">p = {ps(p)}</text>')
# ---------- BAND 3: denominator comparison ----------
TOP=552; ROW=24; AX0=330; AXW=730
NINE=[m for m in ORDER if m!='Valeryl-CoA']
out.append(f'<rect x="0" y="{TOP-18}" width="1180" height="{9*ROW+62}" rx="4" class="band"/>')
out.append(f'<text x="16" y="{TOP-28}" class="sec">What the denominator choice does<tspan class="secsub" dx="10">log₂(K27M / KO) of each share under the nine- and ten-channel denominators</tspan></text>')
LO,HI=-2.0,5.6
def sx(v): return AX0+(v-LO)/(HI-LO)*AXW
rows=sorted([rec(m) for m in NINE],key=lambda r:-r['nrm_log2FC'])
out.append(f'<line x1="{sx(0)}" y1="{TOP-4}" x2="{sx(0)}" y2="{TOP+9*ROW-6}" class="zero"/>')
for t in [-2,-1,0,1,2,3,4,5]:
    out.append(f'<line x1="{sx(t)}" y1="{TOP-4}" x2="{sx(t)}" y2="{TOP+9*ROW-6}" class="grid"/>')
    out.append(f'<text x="{sx(t)}" y="{TOP+9*ROW+10}" class="dbtick">{t:+d}</text>')
out.append(f'<text x="{sx(1.8)}" y="{TOP+9*ROW+24}" class="dbaxis">log₂ fold change of share (K27M / KO)</text>')
for j,r in enumerate(rows):
    yy=TOP+10+j*ROW
    out.append(f'<text x="{AX0-30}" y="{yy+3}" class="dblab">{esc(r["met"].replace("-CoA",""))}</text>')
    flip=r['nrm_log2FC']*r['n9_log2FC']<0
    out.append(f'<line x1="{sx(r["n9_log2FC"])}" y1="{yy}" x2="{sx(r["nrm_log2FC"])}" y2="{yy}" class="{"dbline flip" if flip else "dbline"}"/>')
    out.append(f'<circle cx="{sx(r["n9_log2FC"]):.1f}" cy="{yy}" r="5.2" class="tdot t-val{" sig" if r["n9_p"]<0.05 else ""}"/>')
    out.append(f'<text x="{sx(r["n9_log2FC"]):.1f}" y="{yy+2.8}" class="tdotl{" sig" if r["n9_p"]<0.05 else ""}">9</text>')
    out.append(f'<circle cx="{sx(r["nrm_log2FC"]):.1f}" cy="{yy}" r="5.2" class="tdot t-leu{" sig" if r["nrm_p"]<0.05 else ""}"/>')
    out.append(f'<text x="{sx(r["nrm_log2FC"]):.1f}" y="{yy+2.8}" class="tdotl{" sig" if r["nrm_p"]<0.05 else ""}">10</text>')
    if flip: out.append(f'<text x="{AX0+AXW+14}" y="{yy+3}" class="tag warn">sign flips</text>')
    out.append(f'<text x="{AX0-200}" y="{yy+3}" class="dbnum">{r["n9_log2FC"]:+.2f}</text>')
    out.append(f'<text x="{AX0-130}" y="{yy+3}" class="dbnum">{r["nrm_log2FC"]:+.2f}</text>')
out.append(f'<text x="{AX0-200}" y="{TOP-4}" class="colh">9-channel</text>')
out.append(f'<text x="{AX0-130}" y="{TOP-4}" class="colh">10-channel</text>')
H=TOP+9*ROW+44
open('svg14.txt','w').write(f'<svg viewBox="0 0 1180 {H}" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="K27M versus KO in differentiation medium, CoA pool composition">\n'+'\n'.join(out)+'\n</svg>')
print('svg14 ok',H)
