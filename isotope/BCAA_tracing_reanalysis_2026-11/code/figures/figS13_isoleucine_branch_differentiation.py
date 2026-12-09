import json
B='/tmp/claude-0/-home-claude/382ff8bb-5525-59d4-8fe7-f7f58739e6ab/scratchpad/snyder/'
N=json.load(open(B+'dm_nodes.json')); S4=json.load(open(B+'s4v2_bars.json'))
def esc(s): return str(s).replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')
def ps(p): return f'{p:.3f}' if p>=0.001 else f'{p:.1e}'.replace('e-0','e−').replace('e-','e−')
out=[]
ENZ=[None,'ACAT1','PCC',None]
PITCH=278; X0=152; BW=28; GAP=58
# ================= ROW 1: normalised pool with labelled sub-bar =================
yb1=250; BH1=128
out.append('<rect x="0" y="46" width="1180" height="268" rx="4" class="band"/>')
out.append('<text x="16" y="36" class="lane t-ile">Isoleucine branch<tspan class="lanesub" dx="12">DIPGXIII K27M · [U-¹³C₆]isoleucine · stem-cell shNT vs differentiation medium · n = 5 v 5</tspan></text>')
top=max(max(r['totDM']+r['totDMsem'],1.0+r['totSCsem'],max(r['totSCpts']),max(r['totDMpts'])) for r in N)*1.16
S=BH1/top
out.append(f'<line x1="{X0-34}" y1="{yb1}" x2="{X0-34}" y2="{yb1-BH1-6}" class="axis"/>')
for t in [0,0.5,1.0,1.5,2.0]:
    if t<=top:
        out.append(f'<line x1="{X0-37}" y1="{yb1-t*S:.1f}" x2="{X0-31}" y2="{yb1-t*S:.1f}" class="axis"/>')
        out.append(f'<text x="{X0-40}" y="{yb1-t*S+3:.1f}" class="ytick">{t:.1f}</text>')
out.append(f'<text x="{X0-40}" y="{yb1-BH1-14}" class="unit">÷ total CoA, SC = 1</text>')
for ni,r in enumerate(N):
    x=X0+ni*PITCH; cx=x+BW+GAP/2
    out.append(f'<text x="{cx}" y="68" class="nname">{esc(r["label"])}</text>')
    out.append(f'<text x="{cx}" y="82" class="niso">{esc(r["sub"])}</text>')
    out.append(f'<line x1="{x-10}" y1="{yb1}" x2="{x+2*BW+GAP+10}" y2="{yb1}" class="axis"/>')
    for dx,tot,sem,lab,pts,kind,nm in [(0,r['totSC'],r['totSCsem'],r['labSC'],r['totSCpts'],'nt','stem cell'),
                                       (BW+GAP,r['totDM'],r['totDMsem'],r['labDM'],r['totDMpts'],'kd','differentiated')]:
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
    fc=r['totDM']/r['totSC']
    cls='fc dn' if (r['p_tot']<0.05 and fc<1) else ('fc up' if (r['p_tot']<0.05 and fc>1) else 'fc ns')
    out.append(f'<text x="{cx}" y="{yb1+28}" class="{cls}">pool ×{fc:.2f}<tspan class="pvin" dx="5">p {ps(r["p_tot"])}</tspan></text>')
    out.append(f'<text x="{cx}" y="{yb1+42}" class="frac">labelled amount ×{r["labDM"]/r["labSC"]:.2f}<tspan class="pvin" dx="5">p {ps(r["p_lab"])}</tspan></text>')
    if ENZ[ni+1] if ni+1<len(ENZ) else None:
        a=x+2*BW+GAP+20; b=X0+(ni+1)*PITCH-18; ay=yb1-BH1*0.52
        out.append(f'<path d="M {a} {ay} L {b-7} {ay}" class="arr"/>')
        out.append(f'<path d="M {b-7} {ay-3.6} L {b} {ay} L {b-7} {ay+3.6} Z" class="ahead"/>')
        out.append(f'<text x="{(a+b)/2}" y="{ay-6}" class="enz">{ENZ[ni+1]}</text>')
# ================= ROW 2: labelled fraction =================
yb2=470; BH2=96
out.append('<rect x="0" y="336" width="1180" height="194" rx="4" class="band"/>')
out.append('<text x="16" y="326" class="sec">Fraction of each pool carrying isoleucine carbon<tspan class="secsub" dx="10">natural-abundance-corrected skeleton isotopologue, % · independent of loading</tspan></text>')
for ni,r in enumerate(N):
    x=X0+ni*PITCH; cx=x+BW+GAP/2
    top2=max(max(r['fracSCpts']),max(r['fracDMpts']),r['fracSC']+r['fracSCsem'],r['fracDM']+r['fracDMsem'])*1.22
    S2=BH2/top2
    out.append(f'<line x1="{x-10}" y1="{yb2}" x2="{x+2*BW+GAP+10}" y2="{yb2}" class="axis"/>')
    out.append(f'<line x1="{x-10}" y1="{yb2-BH2-8}" x2="{x-10}" y2="{yb2}" class="axis"/>')
    out.append(f'<text x="{x-13}" y="{yb2-BH2-2}" class="ytick">{top2:.1f}%</text>')
    out.append(f'<text x="{x-13}" y="{yb2+3}" class="ytick">0</text>')
    for dx,mv,sem,pts,kind,nm in [(0,r['fracSC'],r['fracSCsem'],r['fracSCpts'],'nt','stem cell'),
                                  (BW+GAP,r['fracDM'],r['fracDMsem'],r['fracDMpts'],'kd','differentiated')]:
        bx=x+dx; h=mv*S2; e=sem*S2
        out.append(f'<rect x="{bx}" y="{yb2-h:.1f}" width="{BW}" height="{h:.1f}" class="lab-ile {kind}f"/>')
        out.append(f'<rect x="{bx}" y="{yb2-h:.1f}" width="{BW}" height="{h:.1f}" class="outl-ile {kind}"/>')
        out.append(f'<line x1="{bx+BW/2}" y1="{yb2-h-e:.1f}" x2="{bx+BW/2}" y2="{yb2-h+min(e,h):.1f}" class="ebar"/>')
        out.append(f'<line x1="{bx+BW/2-4}" y1="{yb2-h-e:.1f}" x2="{bx+BW/2+4}" y2="{yb2-h-e:.1f}" class="ebar"/>')
        for j,v in enumerate(pts):
            out.append(f'<circle cx="{bx+BW/2+(j-2)*4.4:.1f}" cy="{yb2-v*S2:.1f}" r="1.9" class="dot {kind}"/>')
        ytm=min([yb2-h-e]+[yb2-v*S2 for v in pts])
        out.append(f'<text x="{bx+BW/2}" y="{ytm-7:.1f}" class="bval">{mv:.1f}%</text>')
        out.append(f'<text x="{bx+BW/2}" y="{yb2+12}" class="xlab">{nm}</text>')
    d=r['fracDM']-r['fracSC']
    cls='fc dn' if (r['p_frac']<0.05 and d<0) else ('fc up' if (r['p_frac']<0.05 and d>0) else 'fc ns')
    out.append(f'<text x="{cx}" y="{yb2+28}" class="{cls}">{d:+.2f} pp  (×{r["fracDM"]/r["fracSC"]:.2f})<tspan class="pvin" dx="5">p {ps(r["p_frac"])}</tspan></text>')
    kk=next(q for q in S4 if q['tracer']=='Iso' and q['met']==r['met'])
    out.append(f'<text x="{cx}" y="{yb2+42}" class="ref">shBCAT1 for comparison: {kk["fracKD"]:.1f}%</text>')
H=552
open('svg13.txt','w').write(f'<svg viewBox="0 0 1180 {H}" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Isoleucine branch, stem cell versus differentiation">\n'+'\n'.join(out)+'\n</svg>')
print('svg13 ok',H)
