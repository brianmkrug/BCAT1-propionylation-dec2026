# Fig S9 (revised): CoA species composition, K27M vs KO, both cell lines.
# One panel per species, ranked vertically with propionyl-CoA at the top.
# Horizontal paired bars; y = cell line; x = % of total CoA pool, scaled per species.
import json, math
D=json.load(open('figS9_species.json'))
out=[]
def esc(s): return str(s).replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')
def P(p):
    if p<1e-4: return 'p &lt; 0.0001'
    if p<1e-3: return f'p = {p:.4f}'
    return f'p = {p:.3f}'
def ticks(top):
    # pick the division that gives a round step (1, 2, 2.5 or 5 x 10^k)
    for n in (4,5,3,2):
        st=top/n; e=10**math.floor(math.log10(st)); f=round(st/e,6)
        if f in (1,2,2.5,5): return n
    return 4
def nice(v):
    e=10**math.floor(math.log10(v)); f=v/e
    for c in (1,1.5,2,2.5,3,4,5,6,8,10):
        if f<=c: return c*e
    return 10*e
NX=16; LX=218; PX=232; PW=780; PXE=PX+PW; PVX=PXE+16
BH=13; BOX=98; PITCH=136; TOP=104
STYLE = r'''<style>
#figS9{--fk:#111;--fm:#555;--fl:#111;--k:#c0392b;--o:#2166ac;
  --disp:"Source Serif 4",Georgia,serif;--bd:"IBM Plex Sans",system-ui,sans-serif;--mn:"IBM Plex Mono",ui-monospace,monospace}
#figS9 .figbg{fill:#fff}
#figS9 .sec{font-family:var(--disp);font-size:16px;font-weight:650;fill:var(--fk)}
#figS9 .secsub{font-family:var(--mn);font-size:11px;font-weight:400;fill:var(--fm)}
#figS9 .credit{font-family:var(--bd);font-size:10.5px;fill:var(--fm);font-style:italic}
#figS9 .met{font-family:var(--bd);font-size:13px;font-weight:600;fill:var(--fk)}
#figS9 .rank{font-family:var(--mn);font-size:10px;fill:var(--fm)}
#figS9 .frame{fill:none;stroke:var(--fl);stroke-width:1}
#figS9 .glab{font-family:var(--bd);font-size:10.5px;font-weight:600;fill:var(--fk);text-anchor:end}
#figS9 .tick{stroke:var(--fl);stroke-width:1}
#figS9 .tlab{font-family:var(--mn);font-size:9px;fill:var(--fk);text-anchor:middle}
#figS9 .bar-k{fill:var(--k);stroke:var(--fl);stroke-width:.9}
#figS9 .bar-o{fill:var(--o);stroke:var(--fl);stroke-width:.9}
#figS9 .ebar{stroke:var(--fk);stroke-width:1.1}
#figS9 .pt{fill:#fff;stroke:var(--fk);stroke-width:.85}
#figS9 .pv{font-family:var(--mn);font-size:9.5px;fill:var(--fk)}
#figS9 .axt{font-family:var(--bd);font-size:11px;fill:var(--fk);text-anchor:middle}
#figS9 .lgt{font-family:var(--bd);font-size:10.5px;fill:var(--fk)}
</style>'''
H=TOP+9*PITCH+24
out.append(f'<rect x="0" y="0" width="1180" height="{H}" class="figbg"/>')
out.append('<text x="16" y="30" class="sec">CoA species composition, K27M vs KO<tspan class="secsub" dx="10">DIPGXIII and BT245 · leucine arm, batch 240911 · n = 5 per group · Welch\'s t-test</tspan></text>')
out.append('<text x="16" y="48" class="credit">Each species as a percentage of that sample\'s total CoA pool (free CoASH + all nine acyl-CoAs). Species ranked by the K27M/KO difference, propionyl-CoA first. Note that the x scale differs between species.</text>')
kx=16; ky=78
for dx,cls,t in [(0,'bar-k','K27M'),(86,'bar-o','KO')]:
    out.append(f'<rect x="{kx+dx}" y="{ky-10}" width="14" height="12" class="{cls}"/>')
    out.append(f'<text x="{kx+dx+19}" y="{ky}" class="lgt">{t}</text>')
out.append(f'<text x="{kx+200}" y="{ky}" class="lgt">bars are means · error bars SEM · open circles are the five replicates · p shown only where p &lt; 0.05</text>')
for i,r in enumerate(D):
    y0=TOP+i*PITCH; bb=y0+BOX
    allv=[v for L in r['lines'].values() for g in ('k','o') for v in L[g]['pts']]
    allv+=[L[g]['m']+L[g]['sem'] for L in r['lines'].values() for g in ('k','o')]
    top=nice(max(allv)*1.06); S=PW/top
    out.append(f'<text x="{NX}" y="{y0+BOX/2+4:.1f}" class="met">{esc(r["met"])}</text>')
    out.append(f'<rect x="{PX}" y="{y0}" width="{PW}" height="{BOX}" class="frame"/>')
    nt=ticks(top)
    for k in range(nt+1):
        v=top/nt*k; xx=PX+v*S
        out.append(f'<line x1="{xx:.1f}" y1="{bb}" x2="{xx:.1f}" y2="{bb+4}" class="tick"/>')
        out.append(f'<text x="{xx:.1f}" y="{bb+15}" class="tlab">{v:g}</text>')
    for gi,(disp,offs) in enumerate([('BT245',(12,28)),('DIPGXIII',(56,72))]):
        L=r['lines'][disp]
        out.append(f'<text x="{LX}" y="{y0+(offs[0]+offs[1]+BH)/2+3:.1f}" class="glab">{disp}</text>')
        for off,gk in [(offs[0],'k'),(offs[1],'o')]:
            g=L[gk]; yy=y0+off; w=g['m']*S; e=g['sem']*S
            out.append(f'<rect x="{PX}" y="{yy}" width="{max(w,0):.1f}" height="{BH}" class="bar-{gk}"/>')
            out.append(f'<line x1="{PX+w-e:.1f}" y1="{yy+BH/2:.1f}" x2="{PX+w+e:.1f}" y2="{yy+BH/2:.1f}" class="ebar"/>')
            out.append(f'<line x1="{PX+w+e:.1f}" y1="{yy+BH/2-3.5:.1f}" x2="{PX+w+e:.1f}" y2="{yy+BH/2+3.5:.1f}" class="ebar"/>')
            for j,v in enumerate(g['pts']):
                out.append(f'<circle cx="{PX+v*S:.1f}" cy="{yy+BH/2+(j-2)*2.1:.1f}" r="2.1" class="pt"/>')
        if L['p']<0.05:
            out.append(f'<text x="{PVX}" y="{y0+(offs[0]+offs[1]+BH)/2+3:.1f}" class="pv">{P(L["p"])}</text>')
out.append(f'<text x="{PX+PW/2}" y="{TOP+9*PITCH-14}" class="axt">% of total CoA pool</text>')
svg=f'''<svg id="figS9" viewBox="0 0 1180 {H}" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="CoA species composition, K27M versus KO, both cell lines">
{STYLE}
{chr(10).join(out)}
</svg>'''
open('svg9.txt','w').write(svg); print('ok',H)
