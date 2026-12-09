# Fig S9, alternative representation (bar form): diverging bars of log2FC(K27M/KO),
# one shared centred x axis. Filled = p < 0.05, open = n.s.; red = up in K27M, blue = up in KO.
import json, math
D=json.load(open('figS9_species.json'))
def esc(s): return str(s).replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')
def P(p):
    if p>=0.05: return None
    if p<1e-4:  return 'p &lt; 0.0001'
    if p<1e-3:  return f'p = {p:.4f}'
    return f'p = {p:.3f}'

W=1180
NX=16; LX=206; PX=222; PW=800; PXE=PX+PW; CX=PX+PW/2.0
VX=PXE+18
ROWH=30; GRP=2*ROWH; GAP=22; PITCH=GRP+GAP
TOP=128
PT=TOP-12; PB=TOP+9*PITCH-GAP+12
H=PB+74

XMAX=2.0
S=(PW/2.0)/XMAX
def X(v): return CX+v*S

BARH=17.0

STYLE = r'''<style>
#figS9B{--fk:#111;--fm:#555;--fl:#111;--up:#c0392b;--dn:#2166ac;
  --disp:"Source Serif 4",Georgia,serif;--bd:"IBM Plex Sans",system-ui,sans-serif;--mn:"IBM Plex Mono",ui-monospace,monospace}
#figS9B .figbg{fill:#fff}
#figS9B .sec{font-family:var(--disp);font-size:17.5px;font-weight:650;fill:var(--fk)}
#figS9B .secsub{font-family:var(--mn);font-size:12px;font-weight:400;fill:var(--fm)}
#figS9B .credit{font-family:var(--bd);font-size:11.5px;fill:var(--fm);font-style:italic}
#figS9B .met{font-family:var(--bd);font-size:14.5px;font-weight:600;fill:var(--fk)}
#figS9B .glab{font-family:var(--bd);font-size:11.5px;font-weight:600;fill:var(--fk);text-anchor:end}
#figS9B .frame{fill:none;stroke:var(--fl);stroke-width:1}
#figS9B .zero{stroke:var(--fl);stroke-width:1.4}
#figS9B .sep{stroke:var(--fl);stroke-width:.5;opacity:.18}
#figS9B .tick{stroke:var(--fl);stroke-width:1}
#figS9B .tlab{font-family:var(--mn);font-size:11px;fill:var(--fk);text-anchor:middle}
#figS9B .bar-up{fill:var(--up);stroke:var(--fl);stroke-width:.9}
#figS9B .bar-dn{fill:var(--dn);stroke:var(--fl);stroke-width:.9}
#figS9B .bar-up.ns{fill:#fff;stroke:var(--up);stroke-width:1.5}
#figS9B .bar-dn.ns{fill:#fff;stroke:var(--dn);stroke-width:1.5}
#figS9B .bar-key{fill:#6b6b6b;stroke:var(--fl);stroke-width:.9}
#figS9B .bar-key.ns{fill:#fff;stroke:#6b6b6b;stroke-width:1.5}
#figS9B .pv{font-family:var(--mn);font-size:11px;fill:var(--fk)}
#figS9B .axt{font-family:var(--bd);font-size:12.5px;fill:var(--fk);text-anchor:middle}
#figS9B .dir{font-family:var(--bd);font-size:11.5px;fill:var(--fm)}
#figS9B .lgt{font-family:var(--bd);font-size:11.5px;fill:var(--fk)}
#figS9B .lgm{font-family:var(--mn);font-size:10.5px;fill:var(--fm);text-anchor:middle}
</style>'''

out=[]
out.append(f'<rect x="0" y="0" width="{W}" height="{H}" class="figbg"/>')
out.append('<text x="16" y="30" class="sec">CoA pool composition, effect size<tspan class="secsub" dx="10">log&#8322; fold change K27M / KO &#183; leucine arm, batch 240911 &#183; n = 5 per group &#183; Welch\'s t-test</tspan></text>')
out.append('<text x="16" y="48" class="credit">Each species as a percentage of that sample\'s total CoA pool (free CoASH + all nine acyl-CoAs), then the ratio of group means. Species ranked by the K27M/KO difference, propionyl-CoA first.</text>')

# legend
ly=92
lx=16
for cls,t in [('bar-up','higher in K27M'),('bar-dn','higher in KO')]:
    out.append(f'<rect x="{lx}" y="{ly-9}" width="16" height="13" class="{cls}"/>')
    out.append(f'<text x="{lx+21}" y="{ly+2}" class="lgt">{t}</text>')
    lx+=168
for cls,t in [('bar-key','p &lt; 0.05 (filled)'),('bar-key ns','n.s. (open)')]:
    out.append(f'<rect x="{lx}" y="{ly-9}" width="16" height="13" class="{cls}"/>')
    out.append(f'<text x="{lx+21}" y="{ly+2}" class="lgt">{t}</text>')
    lx+=180
out.append(f'<text x="{lx}" y="{ly+2}" class="lgt">exact p shown where p &lt; 0.05</text>')

# plot frame and zero rule
out.append(f'<rect x="{PX}" y="{PT}" width="{PW}" height="{PB-PT}" class="frame"/>')
out.append(f'<line x1="{CX:.1f}" y1="{PT}" x2="{CX:.1f}" y2="{PB}" class="zero"/>')

for i,r in enumerate(D):
    gy=TOP+i*PITCH
    if i: out.append(f'<line x1="{PX}" y1="{gy-GAP/2:.1f}" x2="{PXE}" y2="{gy-GAP/2:.1f}" class="sep"/>')
    out.append(f'<text x="{NX}" y="{gy+GRP/2+4:.1f}" class="met">{esc(r["met"])}</text>')
    for j,ln in enumerate(('BT245','DIPGXIII')):
        L=r['lines'][ln]; y=gy+ROWH/2+j*ROWH
        lfc=L['log2FC']; p=L['p']
        cls='up' if lfc>=0 else 'dn'
        sig = p<0.05
        x0,x1=(CX,X(lfc)) if lfc>=0 else (X(lfc),CX)
        out.append(f'<text x="{LX}" y="{y+3.5:.1f}" class="glab">{ln}</text>')
        out.append(f'<rect x="{x0:.1f}" y="{y-BARH/2:.1f}" width="{max(x1-x0,0.8):.1f}" height="{BARH}" '
                   f'class="bar-{cls}{"" if sig else " ns"}"/>')
        pt=P(p)
        if pt: out.append(f'<text x="{VX}" y="{y+4:.1f}" class="pv">{pt}</text>')

# axis
ay=PB
for v in [-2,-1.5,-1,-0.5,0,0.5,1,1.5,2]:
    out.append(f'<line x1="{X(v):.1f}" y1="{ay}" x2="{X(v):.1f}" y2="{ay+5}" class="tick"/>')
    out.append(f'<text x="{X(v):.1f}" y="{ay+18}" class="tlab">{v:g}</text>')
out.append(f'<text x="{CX:.1f}" y="{ay+40}" class="axt">log&#8322; fold change (K27M / KO)</text>')
out.append(f'<text x="{PX+8}" y="{ay+40}" class="dir">&#8592; higher in KO</text>')
out.append(f'<text x="{PXE-8}" y="{ay+40}" class="dir" text-anchor="end">higher in K27M &#8594;</text>')

svg=(f'<svg id="figS9B" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" '
     f'width="{W}" height="{H}" role="img" aria-label="Diverging bar plot of log2 fold change for nine CoA species">'
     +STYLE+'\n'+'\n'.join(out)+'</svg>')
open('svg21.txt','w').write(svg)

cap=('Bars are log&#8322; of the ratio of group means for each species expressed as a percentage of that sample\'s '
     'total CoA pool, drawn from zero. Filled bars are significant by Welch two-tailed t-test, open bars are not; '
     'red is higher in K27M, blue higher in KO. Exact p values are printed at the right of a row only where '
     'p &lt; 0.05. Valeryl-CoA is excluded as a contaminated channel.')
head=open('head21.html').read()
page=('<!doctype html><html lang="en"><head><meta charset="utf-8">'
      '<meta name="viewport" content="width=device-width,initial-scale=1">'+head+'</head><body><div class="wrap">'
      '<header><h1>CoA pool composition &mdash; effect size</h1>'
      '<p class="lede">Figure S9, alternative representation in bar form: one centred log&#8322; axis for all nine species, '
      'K27M versus KO in BT245 and DIPGXIII.</p>'
      '<p class="meta">batch 240911 &#183; leucine arm &#183; stem-cell medium &#183; n = 5 per group</p></header>'
      f'<section><div class="mapframe">{svg}</div><p class="cap">{cap}</p></section>'
      '</div></body></html>')
open('page21.html','w').write(page)
print('H =',H,'  XMAX =',XMAX)
print('max |lfc| =',max(abs(L["log2FC"]) for r in D for L in r["lines"].values()))
