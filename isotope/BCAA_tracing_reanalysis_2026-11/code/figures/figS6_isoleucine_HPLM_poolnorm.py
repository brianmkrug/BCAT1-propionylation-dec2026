# Fig S6 (revised): isoleucine branch in HPLM, K27M vs KO, in the Fig S11 panel style.
# Bar height = metabolite / TOTAL CoA pool (ten channels), scaled so K27M = 1.00 at each node.
# Solid lower portion = the labelled part of that pool. K27M red, KO blue.
import json, math, sys
MODE = sys.argv[1] if len(sys.argv)>1 else 'ten'
B=json.load(open('figS6_nodes.json')); D=B[MODE]; M=B['meta']
WTOT=980
STYLE = r'''<style>
#figS6{--fk:#111;--fm:#555;--fl:#111;--k:#c0392b;--o:#2166ac;
  --disp:"Source Serif 4",Georgia,serif;--bd:"IBM Plex Sans",system-ui,sans-serif;--mn:"IBM Plex Mono",ui-monospace,monospace}
#figS6 .figbg{fill:#fff}
#figS6 .sec{font-family:var(--disp);font-size:16px;font-weight:650;fill:var(--fk)}
#figS6 .secsub{font-family:var(--mn);font-size:11px;font-weight:400;fill:var(--fm)}
#figS6 .credit{font-family:var(--bd);font-size:10.5px;fill:var(--fm);font-style:italic}
#figS6 .frame{fill:none;stroke:var(--fl);stroke-width:1}
#figS6 .ntitle{font-family:var(--bd);font-size:11.5px;font-weight:600;fill:var(--fk);text-anchor:middle}
#figS6 .niso{font-family:var(--mn);font-size:9px;fill:var(--fm);text-anchor:middle}
#figS6 .ylab{font-family:var(--bd);font-size:11px;fill:var(--fk);text-anchor:middle}
#figS6 .tick{stroke:var(--fl);stroke-width:1}
#figS6 .tlab{font-family:var(--mn);font-size:9.5px;fill:var(--fk);text-anchor:end}
#figS6 .xlab{font-family:var(--bd);font-size:10px;font-weight:600;fill:var(--fk);text-anchor:middle}
#figS6 .fracl{font-family:var(--mn);font-size:9px;fill:var(--fm);text-anchor:middle}
#figS6 .pv{font-family:var(--mn);font-size:9px;fill:var(--fk);text-anchor:middle}
#figS6 .pv.ns{fill:var(--fm)}
#figS6 .ebar{stroke:var(--fk);stroke-width:1.1}
#figS6 .pt{fill:#fff;stroke:var(--fk);stroke-width:.9}
#figS6 .barout{fill:none;stroke:var(--fl);stroke-width:1}
#figS6 .parr{stroke:var(--fm);stroke-width:1.5;fill:none}
#figS6 .ahead{fill:var(--fm)}
#figS6 .penz{font-family:var(--bd);font-size:9.5px;font-style:italic;fill:var(--fk)}
#figS6 .lgt{font-family:var(--bd);font-size:10.5px;fill:var(--fk)}
#figS6 .foot{font-family:var(--bd);font-size:9.5px;fill:var(--fm)}
#figS6 .lab-k{fill:var(--k)} #figS6 .rem-k{fill:var(--k);fill-opacity:.26}
#figS6 .lab-o{fill:var(--o)} #figS6 .rem-o{fill:var(--o);fill-opacity:.26}
#figS6 .lab-leg{fill:#444} #figS6 .rem-leg{fill:#444;fill-opacity:.26}
</style>'''
out=[]
def esc(s): return str(s).replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')
def P(p):
    if p<1e-4: return 'p &lt; 0.0001'
    if p<1e-3: return f'p = {p:.4f}'
    return f'p = {p:.3f}'
def nice(v):
    e=10**math.floor(math.log10(v)); f=v/e
    for c in (1,1.5,2,2.5,3,4,5,6,8,10):
        if f<=c: return c*e
    return 10*e
def floored(fr,ceil): return ceil is not None and fr<=1.5*ceil

W=146; P_=230; X0=92; BH=150
TOPY=78; LANE=100; bt=LANE+58; bb=bt+BH
den = 'ten channels, valeryl included' if MODE=='ten' else 'nine channels, valeryl excluded'
out.append(f'<text x="16" y="30" class="sec">Isoleucine branch in HPLM, K27M vs KO'
           f'<tspan class="secsub" dx="10">DIPGXIII &#183; [U-&#185;&#179;C&#8326;]isoleucine &#183; batch 240911 &#183; '
           f'n = {M["nK"]} v {M["nO"]} &#183; Welch\'s t-test</tspan></text>')
out.append(f'<text x="16" y="48" class="credit">Bar height = metabolite &#247; total CoA pool ({den}), scaled so K27M = 1.00 at every node. '
           f'Solid lower portion = the labelled part of that pool.</text>')
lx=16; ly=TOPY-6
for dx,cl,lab in [(0,'k','K27M'),(132,'o','KO')]:
    out.append(f'<rect x="{lx+dx}" y="{ly-15}" width="14" height="16" class="rem-{cl}"/>')
    out.append(f'<rect x="{lx+dx}" y="{ly-6}" width="14" height="7" class="lab-{cl}"/>')
    out.append(f'<rect x="{lx+dx}" y="{ly-15}" width="14" height="16" class="barout"/>')
    out.append(f'<text x="{lx+dx+20}" y="{ly}" class="lgt">{lab}</text>')
out.append(f'<text x="{lx+252}" y="{ly}" class="lgt">solid = labelled &#183; pale = unlabelled remainder &#183; dots = replicates &#183; '
           f'error bars SEM on the pool &#183; % under each bar = labelled fraction of that pool</text>')
out.append(f'<text x="26" y="{(bt+bb)/2:.1f}" class="ylab" transform="rotate(-90 26 {(bt+bb)/2:.1f})">Pool &#247; total CoA (K27M = 1)</text>')
anyfloor=False
for ni,r in enumerate(D):
    x=X0+ni*P_
    top=nice(max(max(r['totKpts']),max(r['totOpts']),r['totK']+r['totKsem'],r['totO']+r['totOsem'])*1.10)
    S=BH/top
    out.append(f'<text x="{x+W/2}" y="{bt-44}" class="ntitle">{esc(r["label"])}</text>')
    out.append(f'<text x="{x+W/2}" y="{bt-32}" class="niso">{esc(r["sub"])}</text>')
    out.append(f'<text x="{x+W/2}" y="{bt-18}" class="pv {"" if r["p_tot"]<0.05 else "ns"}">pool&#160; {P(r["p_tot"])}</text>')
    out.append(f'<text x="{x+W/2}" y="{bt-6}" class="pv {"" if r["p_frac"]<0.05 else "ns"}">label {P(r["p_frac"])}</text>')
    out.append(f'<rect x="{x}" y="{bt}" width="{W}" height="{BH}" class="frame"/>')
    for k in range(6):
        v=top/5*k; yy=bb-v*S
        out.append(f'<line x1="{x-4}" y1="{yy:.1f}" x2="{x}" y2="{yy:.1f}" class="tick"/>')
        out.append(f'<text x="{x-7}" y="{yy+3.4:.1f}" class="tlab">{v:g}</text>')
    BW=32
    for dx,cl,tot,sem,lb,pts,frac,nm in [
            (24,'k',r['totK'],r['totKsem'],r['labK'],r['totKpts'],r['fracK'],'K27M'),
            (90,'o',r['totO'],r['totOsem'],r['labO'],r['totOpts'],r['fracO'],'KO')]:
        bx=x+dx; h=tot*S; hl=lb*S; e=sem*S
        out.append(f'<rect x="{bx}" y="{bb-h:.1f}" width="{BW}" height="{h:.1f}" class="rem-{cl}"/>')
        if hl>0.4: out.append(f'<rect x="{bx}" y="{bb-hl:.1f}" width="{BW}" height="{hl:.1f}" class="lab-{cl}"/>')
        out.append(f'<rect x="{bx}" y="{bb-h:.1f}" width="{BW}" height="{h:.1f}" class="barout"/>')
        out.append(f'<line x1="{bx+BW/2}" y1="{bb-h-e:.1f}" x2="{bx+BW/2}" y2="{bb-h+min(e,h):.1f}" class="ebar"/>')
        out.append(f'<line x1="{bx+BW/2-5}" y1="{bb-h-e:.1f}" x2="{bx+BW/2+5}" y2="{bb-h-e:.1f}" class="ebar"/>')
        for j,v in enumerate(pts):
            out.append(f'<circle cx="{bx+BW/2+(j-2)*4.4:.1f}" cy="{bb-v*S:.1f}" r="2.6" class="pt"/>')
        out.append(f'<text x="{bx+BW/2}" y="{bb+14}" class="xlab">{nm}</text>')
        fl=floored(frac,r['ceiling'])
        if fl: anyfloor=True
        out.append(f'<text x="{bx+BW/2}" y="{bb+27}" class="fracl">{frac:.1f}%{"&#8224;" if fl else ""}</text>')
    if r['enz']:
        a=x+W+6; b2=x+P_-34; ay=bt+BH*0.42
        d=' stroke-dasharray="5 3"' if r['dash'] else ''
        out.append(f'<line x1="{a}" y1="{ay:.1f}" x2="{b2-6}" y2="{ay:.1f}" class="parr"{d} marker-end="url(#pah)"/>')
        parts=r['enz'].split(' · ')
        for q,t in enumerate(parts if len(parts)<=2 else [' · '.join(parts)]):
            out.append(f'<text x="{(a+b2)/2}" y="{ay-9-(len(parts)-1-q)*11:.1f}" class="penz" text-anchor="middle">{esc(t)}</text>')
FY=bb+48
if anyfloor:
    out.append(f'<text x="16" y="{FY}" class="foot">&#8224; labelled fraction is at or below 1.5&#215; the batch noise ceiling for that species '
               f'(240911: HMG-CoA 0.17%, succinyl-CoA 0.48%) &#8212; treat as not detected rather than as a measurement.</text>')
H=FY+16
svg=f'''<svg id="figS6" viewBox="0 0 {WTOT} {H}" width="{WTOT}" height="{H}" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Isoleucine branch in HPLM, pool and labelled fraction, K27M versus KO">
STYLEBLOCK
<defs><marker id="pah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" class="ahead"/></marker></defs>
<rect x="0" y="0" width="{WTOT}" height="{H}" class="figbg"/>
{chr(10).join(out)}
</svg>'''
svg=svg.replace('STYLEBLOCK',STYLE)
open(f'svg6_{MODE}.txt','w').write(svg)
cap=('Bars are the metabolite summed over all isotopologues, divided by that sample total CoA pool '
     f'({den}), then scaled so the K27M group mean is 1.00 at each node; the solid lower portion is that value '
     'multiplied by the skeleton-isotopologue fraction. Error bars SEM on the pool, open circles the five replicates. '
     'The percentage under each bar is the labelled fraction of that pool. p values are Welch two-tailed, separately '
     'for the pool and for the labelled fraction.')
head=open('head22.html').read()
page=('<!doctype html><html lang="en"><head><meta charset="utf-8">'
      '<meta name="viewport" content="width=device-width,initial-scale=1">'+head+'</head><body><div class="wrap">'
      '<header><h1>Isoleucine branch in HPLM</h1>'
      '<p class="lede">Figure S6, revised: pool normalised to the total CoA pool, K27M versus KO in DIPGXIII.</p>'
      f'<p class="meta">batch 240911 &#183; HPLM &#183; isoleucine tracer &#183; n = {M["nK"]} v {M["nO"]}</p></header>'
      f'<section><div class="mapframe">{svg}</div><p class="cap">{cap}</p></section>'
      '</div></body></html>')
open(f'page6_{MODE}.html','w').write(page)
print('mode',MODE,' H',H)
