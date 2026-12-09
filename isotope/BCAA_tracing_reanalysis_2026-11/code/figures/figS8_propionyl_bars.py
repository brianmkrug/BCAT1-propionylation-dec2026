import json, math, random
random.seed(7)
D=json.load(open('/tmp/claude-0/-home-claude/382ff8bb-5525-59d4-8fe7-f7f58739e6ab/scratchpad/snyder/propionyl_bars.json'))
out=[]
def esc(s): return str(s).replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')
PW=142; BH=92; BW=24; GAP=16
def panel(x,yb,rec,mode):
    if mode=='raw':
        K,Ks,O,Os=rec['rawK'],rec['rawKsem'],rec['rawO'],rec['rawOsem']
        pK,pO=rec['rawKpts'],rec['rawOpts']; p=rec['raw_p']; fc=rec['raw_FC']; sc=1e6; unit='×10⁶'
        fmt=lambda v:f'{v/sc:.2f}'
    else:
        K,Ks,O,Os=rec['nrmK'],rec['nrmKsem'],rec['nrmO'],rec['nrmOsem']
        pK,pO=rec['nrmKpts'],rec['nrmOpts']; p=rec['nrm_p']; fc=rec['nrm_FC']; sc=1.0; unit='%'
        fmt=lambda v:f'{v:.2f}'
    top=max(max(pK),max(pO),K+Ks,O+Os)*1.18
    S=BH/top
    out.append(f'<line x1="{x-6}" y1="{yb}" x2="{x+BW*2+GAP+10}" y2="{yb}" class="axis"/>')
    out.append(f'<line x1="{x-6}" y1="{yb-BH-10}" x2="{x-6}" y2="{yb}" class="axis"/>')
    out.append(f'<text x="{x-9}" y="{yb-BH-4}" class="ytick">{fmt(top)}</text>')
    out.append(f'<text x="{x-9}" y="{yb+3}" class="ytick">0</text>')
    for dx,m,sem,pts,kind in [(0,K,Ks,pK,'k'),(BW+GAP,O,Os,pO,'o')]:
        bx=x+dx; h=m*S
        out.append(f'<rect x="{bx}" y="{yb-h}" width="{BW}" height="{h}" class="bar {kind}"/>')
        e=sem*S
        out.append(f'<line x1="{bx+BW/2}" y1="{yb-h-e}" x2="{bx+BW/2}" y2="{yb-h+min(e,h)}" class="ebar"/>')
        out.append(f'<line x1="{bx+BW/2-4}" y1="{yb-h-e}" x2="{bx+BW/2+4}" y2="{yb-h-e}" class="ebar"/>')
        for i,v in enumerate(pts):
            jx=bx+BW/2+(i-2)*4.4
            out.append(f'<circle cx="{jx:.1f}" cy="{yb-v*S:.1f}" r="2.3" class="dot {kind}"/>')
        out.append(f'<text x="{bx+BW/2}" y="{yb+13}" class="xlab">{"K27M" if kind=="k" else "KO"}</text>')
    out.append(f'<text x="{x+(BW*2+GAP)/2}" y="{yb+26}" class="fc">{fc:.2f}×</text>')
    cls='pv sig' if p<0.05 else 'pv'
    ps=f'p = {p:.4f}' if p>=0.0001 else f'p = {p:.0e}'
    out.append(f'<text x="{x+(BW*2+GAP)/2}" y="{yb+37}" class="{cls}">{ps}</text>')
    out.append(f'<text x="{x-9}" y="{yb-BH-18}" class="unit">{unit}</text>')

def header(x,yb,rec):
    c=rec['ctx'].split(' · ')
    out.append(f'<text x="{x+(BW*2+GAP)/2}" y="{yb}" class="ctx">{esc(c[0])}</text>')
    out.append(f'<text x="{x+(BW*2+GAP)/2}" y="{yb+11}" class="ctx2">{esc(c[1])}</text>')
    out.append(f'<text x="{x+(BW*2+GAP)/2}" y="{yb+23}" class="trc">{esc(rec["tracer"])}</text>')

X0=78
out.append('<rect x="0" y="34" width="1180" height="220" rx="4" class="band"/>')
out.append('<text x="16" y="24" class="sec">A — as provided<tspan class="secsub" dx="10">Sum(Peak Area) column, straight from the workbook · no normalisation</tspan></text>')
for i,r in enumerate(D):
    x=X0+i*PW
    header(x,60,r)
    panel(x,200,r,'raw')
out.append('<rect x="0" y="300" width="1180" height="212" rx="4" class="band"/>')
out.append('<text x="16" y="290" class="sec">B — normalised<tspan class="secsub" dx="10">same values ÷ total CoA (free CoASH + 8 acyl-CoA species) in the same sample</tspan></text>')
for i,r in enumerate(D):
    x=X0+i*PW
    panel(x,458,r,'nrm')
    out.append(f'<text x="{x+(BW*2+GAP)/2}" y="322" class="trc">{esc(r["tracer"])}</text>')
out.append('<text x="16" y="536" class="foot">Propionyl-CoA. Bars are group means, error bars SEM, dots are the five biological replicates. Welch unequal-variance two-tailed t-test. Every comparison is n = 5 vs 5 within a single tracer.</text>')
out.append('<text x="16" y="551" class="foot">Fold change is K27M ÷ KO, so values above 1.00 support the Figure 4B direction. Panel B axis is propionyl-CoA as a percentage of the total CoA pool measured in that sample.</text>')
svg=f'''<svg viewBox="0 0 1180 566" width="1180" height="566" role="img" aria-label="Propionyl-CoA abundance K27M versus KO across eight tracer-matched comparisons, raw and normalised to total CoA">
{''.join(out)}
</svg>'''
open('svg8.txt','w').write(svg); print(len(svg))
