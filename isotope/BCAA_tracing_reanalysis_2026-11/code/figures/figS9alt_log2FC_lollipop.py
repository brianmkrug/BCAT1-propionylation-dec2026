# Fig S9, alternative representation: lollipop of log2FC(K27M/KO), one shared centred x axis.
# Dot area encodes significance; red = up in K27M, blue = up in KO.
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
TOP=150
PT=TOP-12; PB=TOP+9*PITCH-GAP+12
H=PB+74

XMAX=2.0
S=(PW/2.0)/XMAX
def X(v): return CX+v*S

BINS=[(1e-4,8.6,'p &lt; 0.0001'),(1e-3,7.0,'p &lt; 0.001'),(1e-2,5.5,'p &lt; 0.01'),(0.05,4.2,'p &lt; 0.05')]
def rad(p):
    for t,r,_ in BINS:
        if p<t: return r,True
    return 3.2,False

STYLE = r'''<style>
#figS9L{--fk:#111;--fm:#555;--fl:#111;--up:#c0392b;--dn:#2166ac;
  --disp:"Source Serif 4",Georgia,serif;--bd:"IBM Plex Sans",system-ui,sans-serif;--mn:"IBM Plex Mono",ui-monospace,monospace}
#figS9L .figbg{fill:#fff}
#figS9L .sec{font-family:var(--disp);font-size:17.5px;font-weight:650;fill:var(--fk)}
#figS9L .secsub{font-family:var(--mn);font-size:12px;font-weight:400;fill:var(--fm)}
#figS9L .credit{font-family:var(--bd);font-size:11.5px;fill:var(--fm);font-style:italic}
#figS9L .met{font-family:var(--bd);font-size:14.5px;font-weight:600;fill:var(--fk)}
#figS9L .glab{font-family:var(--bd);font-size:11.5px;font-weight:600;fill:var(--fk);text-anchor:end}
#figS9L .frame{fill:none;stroke:var(--fl);stroke-width:1}
#figS9L .zero{stroke:var(--fl);stroke-width:1.4}
#figS9L .sep{stroke:var(--fl);stroke-width:.5;opacity:.18}
#figS9L .tick{stroke:var(--fl);stroke-width:1}
#figS9L .tlab{font-family:var(--mn);font-size:11px;fill:var(--fk);text-anchor:middle}
#figS9L .stem-up{stroke:var(--up);stroke-width:2.2}
#figS9L .stem-dn{stroke:var(--dn);stroke-width:2.2}
#figS9L .dot-up{fill:var(--up);stroke:var(--fl);stroke-width:.9}
#figS9L .dot-dn{fill:var(--dn);stroke:var(--fl);stroke-width:.9}
#figS9L .dot-up.ns{fill:#fff;stroke:var(--up);stroke-width:1.6}
#figS9L .dot-dn.ns{fill:#fff;stroke:var(--dn);stroke-width:1.6}
#figS9L .dot-key{fill:#6b6b6b;stroke:var(--fl);stroke-width:.9}
#figS9L .dot-key.ns{fill:#fff;stroke:#6b6b6b;stroke-width:1.6}
#figS9L .pv{font-family:var(--mn);font-size:11px;fill:var(--fk)}
#figS9L .axt{font-family:var(--bd);font-size:12.5px;fill:var(--fk);text-anchor:middle}
#figS9L .dir{font-family:var(--bd);font-size:11.5px;fill:var(--fm)}
#figS9L .lgt{font-family:var(--bd);font-size:11.5px;fill:var(--fk)}
#figS9L .lgm{font-family:var(--mn);font-size:10.5px;fill:var(--fm);text-anchor:middle}
</style>'''

out=[]
out.append(f'<rect x="0" y="0" width="{W}" height="{H}" class="figbg"/>')
out.append('<text x="16" y="30" class="sec">CoA pool composition, effect size<tspan class="secsub" dx="10">log&#8322; fold change K27M / KO &#183; leucine arm, batch 240911 &#183; n = 5 per group &#183; Welch\'s t-test</tspan></text>')
out.append('<text x="16" y="48" class="credit">Each species as a percentage of that sample\'s total CoA pool (free CoASH + all nine acyl-CoAs), then the ratio of group means. Species ranked by the K27M/KO difference, propionyl-CoA first.</text>')

# legend
ly=84
out.append(f'<text x="16" y="{ly+4}" class="lgt">Dot size = significance</text>')
lx=170
for t,r,lab in BINS:
    out.append(f'<circle cx="{lx}" cy="{ly}" r="{r}" class="dot-key"/>')
    out.append(f'<text x="{lx}" y="{ly+22}" class="lgm">{lab}</text>')
    lx+=104
out.append(f'<circle cx="{lx}" cy="{ly}" r="3.2" class="dot-key ns"/>')
out.append(f'<text x="{lx}" y="{ly+22}" class="lgm">n.s.</text>')
lx+=110
out.append(f'<circle cx="{lx}" cy="{ly}" r="6.5" class="dot-up"/>')
out.append(f'<text x="{lx+13}" y="{ly+4}" class="lgt">higher in K27M</text>')
lx+=136
out.append(f'<circle cx="{lx}" cy="{ly}" r="6.5" class="dot-dn"/>')
out.append(f'<text x="{lx+13}" y="{ly+4}" class="lgt">higher in KO</text>')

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
        rr,sig=rad(p)
        out.append(f'<text x="{LX}" y="{y+3.5:.1f}" class="glab">{ln}</text>')
        out.append(f'<line x1="{CX:.1f}" y1="{y:.1f}" x2="{X(lfc):.1f}" y2="{y:.1f}" class="stem-{cls}"/>')
        out.append(f'<circle cx="{X(lfc):.1f}" cy="{y:.1f}" r="{rr}" class="dot-{cls}{"" if sig else " ns"}"/>')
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

svg=(f'<svg id="figS9L" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" '
     f'width="{W}" height="{H}" role="img" aria-label="Lollipop plot of log2 fold change for nine CoA species">'
     +STYLE+'\n'+'\n'.join(out)+'</svg>')
open('svg20.txt','w').write(svg)

cap=('Dots are log&#8322; of the ratio of group means for each species expressed as a percentage of that sample\'s '
     'total CoA pool; stems run to zero. Dot area encodes the Welch two-tailed p value in the bins shown; open '
     'dots are not significant. Red is higher in K27M, blue higher in KO. Exact p values are printed at the right '
     'of a row only where p &lt; 0.05. Valeryl-CoA is excluded as a contaminated channel.')
head=open('head20.html').read()
page=('<!doctype html><html lang="en"><head><meta charset="utf-8">'
      '<meta name="viewport" content="width=device-width,initial-scale=1">'+head+'</head><body><div class="wrap">'
      '<header><h1>CoA pool composition &mdash; effect size</h1>'
      '<p class="lede">Figure S9, alternative representation: one centred log&#8322; axis for all nine species, '
      'K27M versus KO in BT245 and DIPGXIII.</p>'
      '<p class="meta">batch 240911 &#183; leucine arm &#183; stem-cell medium &#183; n = 5 per group</p></header>'
      f'<section><div class="mapframe">{svg}</div><p class="cap">{cap}</p></section>'
      '</div></body></html>')
open('page20.html','w').write(page)
print('H =',H,'  XMAX =',XMAX)
print('max |lfc| =',max(abs(L["log2FC"]) for r in D for L in r["lines"].values()))
