import json, math
B='/tmp/claude-0/-home-claude/382ff8bb-5525-59d4-8fe7-f7f58739e6ab/scratchpad/snyder/'
N=json.load(open(B+'dmko_nodes.json')); REP=json.load(open(B+'replication.json'))
def esc(s): return str(s).replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')
def ps(p): return f'{p:.3f}' if p>=0.001 else f'{p:.1e}'.replace('e-0','e−').replace('e-','e−')
out=[]
PITCH=278; X0=152; BW=28; GAP=58
ENZ=[None,'ACAT1','PCC',None]
NF={'Valeryl-CoA':1.065,'Propionyl-CoA':0.977,'Succinyl-CoA':0.475,'3HMG-CoA':0.168}
# ---- ROW 1: pool
yb1=252; BH1=124
out.append('<rect x="0" y="46" width="1180" height="272" rx="4" class="band"/>')
out.append('<text x="16" y="36" class="lane t-ile">Isoleucine branch in differentiation medium<tspan class="lanesub" dx="12">DIPGXIII K27M vs KO · [U-¹³C₆]isoleucine · batch 240911 · n = 5 v 5 · pool ÷ ten-channel total CoA</tspan></text>')
top=max(max(r['totK']+r['totKsem'],1.0+r['totOsem'],max(r['totKpts']),max(r['totOpts'])) for r in N)*1.16
S=BH1/top
out.append(f'<line x1="{X0-34}" y1="{yb1}" x2="{X0-34}" y2="{yb1-BH1-6}" class="axis"/>')
for t in [0,0.5,1.0,1.5]:
    if t<=top:
        out.append(f'<line x1="{X0-37}" y1="{yb1-t*S:.1f}" x2="{X0-31}" y2="{yb1-t*S:.1f}" class="axis"/>')
        out.append(f'<text x="{X0-40}" y="{yb1-t*S+3:.1f}" class="ytick">{t:.1f}</text>')
out.append(f'<text x="{X0-40}" y="{yb1-BH1-14}" class="unit">÷ total CoA, KO = 1</text>')
for ni,r in enumerate(N):
    x=X0+ni*PITCH; cx=x+BW+GAP/2
    out.append(f'<text x="{cx}" y="68" class="nname">{esc(r["label"])}</text>')
    out.append(f'<text x="{cx}" y="82" class="niso">{esc(r["sub"])}</text>')
    out.append(f'<line x1="{x-10}" y1="{yb1}" x2="{x+2*BW+GAP+10}" y2="{yb1}" class="axis"/>')
    for dx,tot,sem,lab,pts,kind,nm in [(0,r['totK'],r['totKsem'],r['labK'],r['totKpts'],'nt','K27M'),
                                       (BW+GAP,r['totO'],r['totOsem'],r['labO'],r['totOpts'],'kd','KO')]:
        bx=x+dx; h=tot*S; hl=lab*S; e=sem*S
        out.append(f'<rect x="{bx}" y="{yb1-h:.1f}" width="{BW}" height="{h:.1f}" class="tot-ile {kind}"/>')
        out.append(f'<rect x="{bx}" y="{yb1-hl:.1f}" width="{BW}" height="{hl:.1f}" class="lab-ile"/>')
        out.append(f'<rect x="{bx}" y="{yb1-h:.1f}" width="{BW}" height="{h:.1f}" class="outl-ile {kind}"/>')
        out.append(f'<line x1="{bx+BW/2}" y1="{yb1-h-e:.1f}" x2="{bx+BW/2}" y2="{yb1-h+min(e,h):.1f}" class="ebar"/>')
        out.append(f'<line x1="{bx+BW/2-4}" y1="{yb1-h-e:.1f}" x2="{bx+BW/2+4}" y2="{yb1-h-e:.1f}" class="ebar"/>')
        for j,v in enumerate(pts):
            out.append(f'<circle cx="{bx+BW/2+(j-2)*4.4:.1f}" cy="{yb1-v*S:.1f}" r="1.9" class="dot {kind}"/>')
        ytm=min([yb1-h-e]+[yb1-v*S for v in pts])
        out.append(f'<text x="{bx+BW/2}" y="{ytm-7:.1f}" class="bval">{tot:.2f}</text>')
        out.append(f'<text x="{bx+BW/2}" y="{yb1+12}" class="xlab">{nm}</text>')
    fc=r['totK']/r['totO']
    cls='fc dn' if (r['p_tot']<0.05 and fc<1) else ('fc up' if (r['p_tot']<0.05 and fc>1) else 'fc ns')
    out.append(f'<text x="{cx}" y="{yb1+28}" class="{cls}">pool ×{fc:.2f}<tspan class="pvin" dx="5">p {ps(r["p_tot"])}</tspan></text>')
    out.append(f'<text x="{cx}" y="{yb1+42}" class="frac">labelled amount ×{r["labK"]/r["labO"] if r["labO"]>0 else float("inf"):.2f}<tspan class="pvin" dx="5">p {ps(r["p_lab"])}</tspan></text>' if r['labO']>0 else f'<text x="{cx}" y="{yb1+42}" class="frac">labelled: KO undetectable</text>')
    if ni+1<len(ENZ) and ENZ[ni+1]:
        a=x+2*BW+GAP+20; b=X0+(ni+1)*PITCH-18; ay=yb1-BH1*0.52
        out.append(f'<path d="M {a} {ay} L {b-7} {ay}" class="arr"/>')
        out.append(f'<path d="M {b-7} {ay-3.6} L {b} {ay} L {b-7} {ay+3.6} Z" class="ahead"/>')
        out.append(f'<text x="{(a+b)/2}" y="{ay-6}" class="enz">{ENZ[ni+1]}</text>')
# ---- ROW 2: labelled fraction
yb2=474; BH2=96
out.append('<rect x="0" y="340" width="1180" height="198" rx="4" class="band"/>')
out.append('<text x="16" y="330" class="sec">Fraction carrying isoleucine carbon<tspan class="secsub" dx="10">corrected skeleton isotopologue, % · dashed line = empirical noise ceiling for that species</tspan></text>')
for ni,r in enumerate(N):
    x=X0+ni*PITCH; cx=x+BW+GAP/2
    top2=max(max(r['fracKpts']),max(r['fracOpts']),r['fracK']+r['fracKsem'],NF[r['met']])*1.26
    S2=BH2/top2
    out.append(f'<line x1="{x-10}" y1="{yb2}" x2="{x+2*BW+GAP+10}" y2="{yb2}" class="axis"/>')
    out.append(f'<line x1="{x-10}" y1="{yb2-BH2-8}" x2="{x-10}" y2="{yb2}" class="axis"/>')
    out.append(f'<text x="{x-13}" y="{yb2-BH2-2}" class="ytick">{top2:.1f}%</text>')
    out.append(f'<text x="{x-13}" y="{yb2+3}" class="ytick">0</text>')
    nfy=yb2-NF[r['met']]*S2
    out.append(f'<line x1="{x-10}" y1="{nfy:.1f}" x2="{x+2*BW+GAP+10}" y2="{nfy:.1f}" class="noise"/>')
    for dx,mv,sem,pts,kind,nm in [(0,r['fracK'],r['fracKsem'],r['fracKpts'],'nt','K27M'),
                                  (BW+GAP,r['fracO'],r['fracOsem'],r['fracOpts'],'kd','KO')]:
        bx=x+dx; h=mv*S2; e=sem*S2
        out.append(f'<rect x="{bx}" y="{yb2-h:.1f}" width="{BW}" height="{max(h,0):.1f}" class="lab-ile {kind}f"/>')
        out.append(f'<rect x="{bx}" y="{yb2-h:.1f}" width="{BW}" height="{max(h,0):.1f}" class="outl-ile {kind}"/>')
        if mv>0:
            out.append(f'<line x1="{bx+BW/2}" y1="{yb2-h-e:.1f}" x2="{bx+BW/2}" y2="{yb2-h+min(e,h):.1f}" class="ebar"/>')
            out.append(f'<line x1="{bx+BW/2-4}" y1="{yb2-h-e:.1f}" x2="{bx+BW/2+4}" y2="{yb2-h-e:.1f}" class="ebar"/>')
        for j,v in enumerate(pts):
            out.append(f'<circle cx="{bx+BW/2+(j-2)*4.4:.1f}" cy="{yb2-v*S2:.1f}" r="1.9" class="dot {kind}"/>')
        ytm=min([yb2-h-e if mv>0 else yb2]+[yb2-v*S2 for v in pts])
        out.append(f'<text x="{bx+BW/2}" y="{ytm-7:.1f}" class="bval">{"n.d." if mv<=0 else f"{mv:.2f}%"}</text>')
        out.append(f'<text x="{bx+BW/2}" y="{yb2+12}" class="xlab">{nm}</text>')
    if r['fracO']>0:
        rat=r['fracK']/r['fracO']
        cls='fc up' if (r['p_frac']<0.05 and rat>1) else ('fc ns' if r['p_frac']>=0.05 else 'fc dn')
        out.append(f'<text x="{cx}" y="{yb2+28}" class="{cls}">K27M / KO = {rat:.2f}×<tspan class="pvin" dx="5">p {ps(r["p_frac"])}</tspan></text>')
    else:
        out.append(f'<text x="{cx}" y="{yb2+28}" class="fc up">KO at the NNLS floor in 5/5</text>')
        out.append(f'<text x="{cx}" y="{yb2+40}" class="pv" text-anchor="middle">test degenerate — report qualitatively</text>')
# ---- ROW 3: replication against HPLM
yb3=676
out.append(f'<rect x="0" y="560" width="1180" height="156" rx="4" class="band"/>')
out.append('<text x="16" y="550" class="sec">The same signature in a second condition<tspan class="secsub" dx="10">K27M / KO ratio of the labelled fraction · HPLM (Fig S6/S7) and differentiation medium</tspan></text>')
LO,HI=math.log2(0.7),math.log2(5.0)
AX0=250; AXW=760
def sx(v): return AX0+(math.log2(v)-LO)/(HI-LO)*AXW
out.append(f'<line x1="{sx(1)}" y1="588" x2="{sx(1)}" y2="{yb3-6}" class="zero"/>')
for t in [0.7,1,1.5,2,3,4,5]:
    out.append(f'<line x1="{sx(t)}" y1="588" x2="{sx(t)}" y2="{yb3-6}" class="grid"/>')
    out.append(f'<text x="{sx(t)}" y="{yb3+8}" class="dbtick">{t:g}×</text>')
out.append(f'<text x="{sx(1.9)}" y="{yb3+22}" class="dbaxis">K27M / KO ratio of the corrected labelled fraction (log scale)</text>')
for j,r in enumerate(REP):
    yy=600+j*18
    out.append(f'<text x="{AX0-14}" y="{yy+3}" class="dblab">{esc(r["label"])}</text>')
    pairs=[(r['hK'],r['hO'],r['hp'],'H','val'),(r['dK'],r['dO'],r['dp'],'D','leu')]
    xs=[]
    for K_,O_,P_,ch,cl in pairs:
        if O_<=0:
            out.append(f'<text x="{sx(4.6)}" y="{yy+3}" class="ndtxt">{ch}: KO n.d.</text>' if ch=='H' else f'<text x="{sx(4.6)+66}" y="{yy+3}" class="ndtxt">{ch}: KO n.d.</text>')
            continue
        v=max(min(K_/O_,5.0),0.7); xs.append(sx(v))
    if len(xs)==2:
        out.append(f'<line x1="{min(xs)}" y1="{yy}" x2="{max(xs)}" y2="{yy}" class="dbline"/>')
    i=0
    for K_,O_,P_,ch,cl in pairs:
        if O_<=0: continue
        v=max(min(K_/O_,5.0),0.7)
        out.append(f'<circle cx="{sx(v):.1f}" cy="{yy}" r="5.2" class="tdot t-{cl}{" sig" if P_<0.05 else ""}"/>')
        out.append(f'<text x="{sx(v):.1f}" y="{yy+2.8}" class="tdotl{" sig" if P_<0.05 else ""}">{ch}</text>')
        i+=1
out.append(f'<text x="{AX0-14}" y="588" class="colh">H  HPLM · D  differentiation</text>')
H=740
open('svg15.txt','w').write(f'<svg viewBox="0 0 1180 {H}" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Isoleucine branch K27M versus KO in differentiation medium">\n'+'\n'.join(out)+'\n</svg>')
print('svg15 ok',H)
