import os,re
BARE=os.environ.get('BARE')=='1'
FS=float(os.environ.get('FS','1'))
def _e(k,d): return float(os.environ.get(k,d))
FMIN=float(os.environ.get('FMIN','0')); FMAX=float(os.environ.get('FMAX','0'))
def _flat(s):
    if not (FMIN and FMAX): return s
    v=sorted(set(float(x) for x in re.findall(r'font-size:([0-9.]+)px',s)))
    lo,hi=v[0],v[-1]
    def m(x):
        return FMIN if hi==lo else FMIN+(x-lo)/(hi-lo)*(FMAX-FMIN)
    return re.sub(r'font-size:([0-9.]+)px',lambda g:'font-size:%.4fpx'%m(float(g.group(1))),s)
TS=float(os.environ.get('TS','1'))
_KEEP=('.anum','.coa')
def _ts(css):
    out=[]
    for part in css.split('}'):
        if not part.strip(): continue
        if any(k in part.split('{')[0] for k in _KEEP): out.append(part+'}'); continue
        out.append(re.sub(r'font-size:([0-9.]+)px',
                   lambda m:'font-size:%.4fpx'%(float(m.group(1))*TS), part)+'}')
    return ''.join(out)
def _fs(s):
    s=_ts(s)
    s=re.sub(r'font-size:([0-9.]+)px',lambda m:'font-size:%.4fpx'%(float(m.group(1))*FS),s)
    s=re.sub(r'stroke-width:([0-9.]+)',lambda m:'stroke-width:%.4f'%(float(m.group(1))*FS),s)
    if os.environ.get('NOBOLD')=='1':
        s=re.sub(r'font-weight:\s*[0-9]+','font-weight:400',s)
    return _flat(s)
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

NX=16; LX=_e('CLX',206); PX=_e('CPX',222); PW=_e('CPW',800); PXE=PX+PW; CX=PX+PW/2.0
W=int(PXE+140)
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
#figS9B{--fk:#111;--fm:#555;--fl:#111;--up:#d1495b;--dn:#2e86ab;
  --disp:Arial,Helvetica,sans-serif;--bd:Arial,Helvetica,sans-serif;--mn:Arial,Helvetica,sans-serif}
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
if not BARE:
    out.append('<text x="16" y="30" class="sec">CoA pool composition, effect size<tspan class="secsub" dx="10">log&#8322; fold change K27M / KO &#183; leucine arm, batch 240911 &#183; n = 5 per group &#183; Welch\'s t-test</tspan></text>')
if not BARE:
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
if not BARE:
    out.append(f'<text x="{lx}" y="{ly+2}" class="lgt">exact p shown where p &lt; 0.05</text>')

# plot frame and zero rule
out.append(f'<rect x="{PX}" y="{PT}" width="{PW}" height="{PB-PT}" class="frame"/>')
out.append(f'<line x1="{CX:.1f}" y1="{PT}" x2="{CX:.1f}" y2="{PB}" class="zero"/>')

for i,r in enumerate(D):
    gy=TOP+i*PITCH
    if i: out.append(f'<line x1="{PX}" y1="{gy-GAP/2:.1f}" x2="{PXE}" y2="{gy-GAP/2:.1f}" class="sep"/>')
    out.append(f'<text x="{NX}" y="{gy+GRP/2+4*TS:.1f}" class="met">{esc(r["met"])}</text>')
    for j,ln in enumerate(('BT245','DIPGXIII')):
        L=r['lines'][ln]; y=gy+ROWH/2+j*ROWH
        lfc=L['log2FC']; p=L['p']
        cls='up' if lfc>=0 else 'dn'
        sig = p<0.05
        x0,x1=(CX,X(lfc)) if lfc>=0 else (X(lfc),CX)
        out.append(f'<text x="{LX}" y="{y+3.5*TS:.1f}" class="glab">{ln}</text>')
        out.append(f'<rect x="{x0:.1f}" y="{y-BARH/2:.1f}" width="{max(x1-x0,0.8):.1f}" height="{BARH}" '
                   f'class="bar-{cls}{"" if sig else " ns"}"/>')
        pt=P(p)
        if pt: out.append(f'<text x="{VX}" y="{y+4*TS:.1f}" class="pv">{pt}</text>')

# axis
ay=PB
for v in [-2,-1.5,-1,-0.5,0,0.5,1,1.5,2]:
    out.append(f'<line x1="{X(v):.1f}" y1="{ay}" x2="{X(v):.1f}" y2="{ay+5}" class="tick"/>')
    out.append(f'<text x="{X(v):.1f}" y="{ay+18*TS:.1f}" class="tlab">{v:g}</text>')
out.append(f'<text x="{CX:.1f}" y="{ay+40*TS:.1f}" class="axt">log&#8322; fold change (K27M / KO)</text>')
if not BARE:   # redundant with the legend, and collides with the axis title at large type
    out.append(f'<text x="{PX+8}" y="{ay+40*TS:.1f}" class="dir">&#8592; higher in KO</text>')
    out.append(f'<text x="{PXE-8}" y="{ay+40*TS:.1f}" class="dir" text-anchor="end">higher in K27M &#8594;</text>')

svg=(f'<svg id="figS9B" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" '
     f'width="{W}" height="{H}" role="img" aria-label="Diverging bar plot of log2 fold change for nine CoA species">'
     +_fs(STYLE)+'\n'+'\n'.join(out)+'</svg>')
open('b_s9.svg','w').write(svg)

cap=('Bars are log&#8322; of the ratio of group means for each species expressed as a percentage of that sample\'s '
     'total CoA pool, drawn from zero. Filled bars are significant by Welch two-tailed t-test, open bars are not; '
     'red is higher in K27M, blue higher in KO. Exact p values are printed at the right of a row only where '
     'p &lt; 0.05. Valeryl-CoA is excluded as a contaminated channel.')
print('s9 bare ok')
