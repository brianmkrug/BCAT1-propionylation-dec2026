import os,re
BARE=os.environ.get('BARE')=='1'
FS=float(os.environ.get('FS','1'))
def _e(k,d): return float(os.environ.get(k,d))
NOENZ=os.environ.get('NOENZ')=='1'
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
# Fig S11, reformatted to the Fig S2 v2 panel-b style.
# Stacked bars: full bar = metabolite / total CoA, scaled so shNT = 1.00 at each node;
# the solid lower portion is the labelled part of that pool.
# shNT = bold branch colour, shBCAT1 = lighter shade of the same colour.
import json, math
STYLE = r'''<style>
#figS11{--fk:#111;--fm:#555;--fl:#111;--ile:#D97706;--val:#7B2D8E;--leu:#1B7837;
  --disp:Arial,Helvetica,sans-serif;--bd:Arial,Helvetica,sans-serif;--mn:Arial,Helvetica,sans-serif}
#figS11 .figbg{fill:#fff}
#figS11 .sec{font-family:var(--disp);font-size:16px;font-weight:650;fill:var(--fk)}
#figS11 .secsub{font-family:var(--mn);font-size:11px;font-weight:400;fill:var(--fm)}
#figS11 .credit{font-family:var(--bd);font-size:10.5px;fill:var(--fm);font-style:italic}
#figS11 .lane{font-family:var(--disp);font-weight:650;font-size:17px}
#figS11 .t-ile{fill:var(--ile)} #figS11 .t-val{fill:var(--val)} #figS11 .t-leu{fill:var(--leu)}
#figS11 .frame{fill:none;stroke:var(--fl);stroke-width:1}
#figS11 .ntitle{font-family:var(--bd);font-size:11.5px;font-weight:600;fill:var(--fk);text-anchor:middle}
#figS11 .niso{font-family:var(--mn);font-size:9px;fill:var(--fm);text-anchor:middle}
#figS11 .isob{font-family:var(--bd);font-size:11.5px;font-weight:700;fill:var(--fk)}
#figS11 .isorest{font-family:var(--mn);font-size:9px;font-weight:400;fill:var(--fm)}
#figS11 .ylab{font-family:var(--bd);font-size:11px;fill:var(--fk);text-anchor:middle}
#figS11 .tick{stroke:var(--fl);stroke-width:1}
#figS11 .tlab{font-family:var(--mn);font-size:9.5px;fill:var(--fk);text-anchor:end}
#figS11 .xlab{font-family:var(--bd);font-size:10px;font-weight:600;fill:var(--fk);text-anchor:middle}
#figS11 .fracl{font-family:var(--mn);font-size:9px;fill:var(--fm);text-anchor:middle}
#figS11 .pv{font-family:var(--mn);font-size:9px;fill:var(--fk);text-anchor:middle}
#figS11 .pv.ns{fill:var(--fm)}
#figS11 .ebar{stroke:var(--fk);stroke-width:1.1}
#figS11 .pt{fill:#fff;stroke:var(--fk);stroke-width:.9}
#figS11 .barout{fill:none;stroke:var(--fl);stroke-width:1}
#figS11 .parr{stroke:var(--fm);stroke-width:1.5;fill:none}
#figS11 .ahead{fill:var(--fm)}
#figS11 .penz{font-family:var(--bd);font-size:9.5px;font-style:italic;fill:var(--fk)}
#figS11 .lgt{font-family:var(--bd);font-size:10.5px;fill:var(--fk)}
#figS11 .lab-ile{fill:var(--ile)} #figS11 .rem-ile{fill:var(--ile);fill-opacity:.30}
#figS11 .lab-ile.kd{fill:var(--ile);fill-opacity:.50} #figS11 .rem-ile.kd{fill:var(--ile);fill-opacity:.13}
#figS11 .lab-val{fill:var(--val)} #figS11 .rem-val{fill:var(--val);fill-opacity:.30}
#figS11 .lab-val.kd{fill:var(--val);fill-opacity:.50} #figS11 .rem-val.kd{fill:var(--val);fill-opacity:.13}
#figS11 .lab-leu{fill:var(--leu)} #figS11 .rem-leu{fill:var(--leu);fill-opacity:.30}
#figS11 .lab-leu.kd{fill:var(--leu);fill-opacity:.50} #figS11 .rem-leu.kd{fill:var(--leu);fill-opacity:.13}
#figS11 .lab-key{fill:#444}
#figS11 .rem-key{fill:#444;fill-opacity:.28}
#figS11 .lab-leg{fill:#444} #figS11 .rem-leg{fill:#444;fill-opacity:.30}
#figS11 .lab-leg.kd{fill:#444;fill-opacity:.50} #figS11 .rem-leg.kd{fill:#444;fill-opacity:.13}
</style>'''
D=json.load(open('s4v2_bars.json'))
out=[]
def esc(s): return str(s).replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')
# See b17.py: the trailing ' . from <ENZYME>' asserts which enzyme made the species.
_ENZSUF=re.compile(r'\s*[\u00b7]?\s*from\s+[A-Z0-9]+\s*$')
_ISO=re.compile(r'^(M\+\d+)(.*)$', re.S)
def isolab(s):
    s=esc(_ENZSUF.sub('', str(s)).strip())
    m=_ISO.match(s)
    if not m: return s
    rest=m.group(2)
    return f'<tspan class="isob">{m.group(1)}</tspan>'+(f'<tspan class="isorest">{rest}</tspan>' if rest.strip() else '')
def P(p):
    if p<1e-4: return 'p &lt; 0.0001'
    if p<1e-3: return f'p = {p:.4f}'
    return f'p = {p:.3f}'
def nice(v):
    e=10**math.floor(math.log10(v)); f=v/e
    for c in (1,1.5,2,2.5,3,4,5,6,8,10):
        if f<=c: return c*e
    return 10*e
LANES=[('Isoleucine','ile','Iso',[('C5-acyl-CoA','ACAT1',False),('Propionyl-CoA','PCC · MMUT',False),
                                  ('Succinyl-CoA','ACLY · HMGCS1',True),('HMG-CoA cytosolic',None,False),
                                  ('Acetyl-CoA',None,False)]),
       ('Valine','val','Val',[('C4-acyl-CoA','ALDH6A1',False),('Propionyl-CoA','PCC · MMUT',False),
                              ('Succinyl-CoA',None,False)]),
       ('Leucine','leu','Leu',[('C5-acyl-CoA','MCC · AUH · HMGCL',False),('3HB-CoA','ACLY · HMGCS1',True),
                               ('HMG-CoA cytosolic',None,False),('Acetyl-CoA',None,False)])]
W=_e('DW',146); P_=_e('DP',230); X0=_e('DX0',92); BH=_e('DBH',150); ROW=_e('DROW',252)
TOPY=78
out.append('<rect x="0" y="0" width="1180" height="100" class="figbg"/>')
if not BARE:
    out.append('<text x="16" y="30" class="sec">Pool and labelled fraction along each BCAA branch<tspan class="secsub" dx="10">DIPGXIII K27M · shNT vs shBCAT1 · batch 240911 · n = 5 v 5 · Welch\'s t-test</tspan></text>')
if not BARE:
    out.append('<text x="16" y="48" class="credit">Bar height = metabolite ÷ total CoA pool, scaled so shNT = 1.00 at every node. Solid lower portion = the labelled part of that pool.</text>')
# legend
_leg=[]
if BARE:
    # bottom right, in the empty fifth column of the leucine lane.
    # appended AFTER the lane loop: each lane paints its own white figbg band.
    lx=X0+4*P_+10; ly=100+2*ROW+150
    _ls=_e('DLEGS',1.0)
    SW,SH,SL=28.0*TS*_ls,32.0*TS*_ls,14.0*TS*_ls
    for dy,cls,lab in [(0*TS,'lab-key','labelled fraction'),(54*TS*_ls,'rem-key','unlabelled fraction')]:
        y0=ly+dy
        _leg.append(f'<rect x="{lx}" y="{y0}" width="{SW}" height="{SH}" class="{cls}"/>')
        _leg.append(f'<rect x="{lx}" y="{y0}" width="{SW}" height="{SH}" class="barout"/>')
        _leg.append(f'<text x="{lx+SW+11*_ls:.1f}" y="{y0+SH-10*TS*_ls:.1f}" class="lgt">{lab}</text>')
else:
    lx=16; ly=TOPY-6
    for dx,nt,lab in [(0,True,'shNT'),(150,False,'shBCAT1')]:
        out.append(f'<rect x="{lx+dx}" y="{ly-15}" width="14" height="16" class="rem-leg{"" if nt else " kd"}"/>')
        out.append(f'<rect x="{lx+dx}" y="{ly-6}" width="14" height="7" class="lab-leg{"" if nt else " kd"}"/>')
        out.append(f'<rect x="{lx+dx}" y="{ly-15}" width="14" height="16" class="barout"/>')
        out.append(f'<text x="{lx+dx+20}" y="{ly}" class="lgt">{lab}</text>')
if not BARE:
    out.append(f'<text x="{lx+310}" y="{ly}" class="lgt">solid = labelled · pale = unlabelled remainder · dots = replicates · error bars SEM on the pool</text>')
for li,(lane,cl,tr,nodes) in enumerate(LANES):
    laneY=100+li*ROW
    bt=laneY+58*TS; bb=bt+BH
    out.append(f'<rect x="0" y="{laneY}" width="1180" height="{ROW}" class="figbg"/>')
    out.append(f'<text x="16" y="{laneY+22*TS:.1f}" class="lane t-{cl}">{lane}</text>')
    ylx=_e('DYL',0) or X0-34*TS      # just left of the tick labels, not out at the margin
    out.append(f'<text x="{ylx:.1f}" y="{(bt+bb)/2:.1f}" class="ylab" transform="rotate(-90 {ylx:.1f} {(bt+bb)/2:.1f})">Pool ÷ total CoA (shNT = 1)</text>')
    for ni,(title,enz,dash) in enumerate(nodes):
        r=next(q for q in D if q['tracer']==tr and q['label']==title)
        x=X0+ni*P_
        top=nice(max(max(r['totNTpts']),max(r['totKDpts']),
                     r['totNT']+r['totNTsem'],r['totKD']+r['totKDsem'])*1.10)
        S=BH/top
        out.append(f'<text x="{x+W/2}" y="{bt-47*TS:.1f}" class="ntitle">{esc(title)}</text>')
        out.append(f'<text x="{x+W/2}" y="{bt-33*TS:.1f}" class="niso">{isolab(r["sub"])}</text>')
        out.append(f'<text x="{x+W/2}" y="{bt-18*TS:.1f}" class="pv {"" if r["p_tot"]<0.05 else "ns"}">pool&#160; {P(r["p_tot"])}</text>')
        out.append(f'<text x="{x+W/2}" y="{bt-6*TS:.1f}" class="pv {"" if r["p_frac"]<0.05 else "ns"}">label {P(r["p_frac"])}</text>')
        out.append(f'<rect x="{x}" y="{bt}" width="{W}" height="{BH}" class="frame"/>')
        for k in range(6):
            v=top/5*k; yy=bb-v*S
            out.append(f'<line x1="{x-4}" y1="{yy:.1f}" x2="{x}" y2="{yy:.1f}" class="tick"/>')
            out.append(f'<text x="{x-7*TS:.1f}" y="{yy+3.4*TS:.1f}" class="tlab">{v:g}</text>')
        BW=W*0.2192
        for dx,tot,sem,lab,pts,frac,nt,nm in [
                (W*0.1644,r['totNT'],r['totNTsem'],r['labNT'],r['totNTpts'],r['fracNT'],True,'shNT'),
                (W*0.6164,r['totKD'],r['totKDsem'],r['labKD'],r['totKDpts'],r['fracKD'],False,'shBCAT1')]:
            bx=x+dx; h=tot*S; hl=lab*S; e=sem*S; k='' if nt else ' kd'
            out.append(f'<rect x="{bx}" y="{bb-h:.1f}" width="{BW}" height="{h:.1f}" class="rem-{cl}{k}"/>')
            out.append(f'<rect x="{bx}" y="{bb-hl:.1f}" width="{BW}" height="{hl:.1f}" class="lab-{cl}{k}"/>')
            out.append(f'<rect x="{bx}" y="{bb-h:.1f}" width="{BW}" height="{h:.1f}" class="barout"/>')
            out.append(f'<line x1="{bx+BW/2}" y1="{bb-h-e:.1f}" x2="{bx+BW/2}" y2="{bb-h+min(e,h):.1f}" class="ebar"/>')
            out.append(f'<line x1="{bx+BW/2-5}" y1="{bb-h-e:.1f}" x2="{bx+BW/2+5}" y2="{bb-h-e:.1f}" class="ebar"/>')
            for j,v in enumerate(pts):
                out.append(f'<circle cx="{bx+BW/2+(j-2)*4.4:.1f}" cy="{bb-v*S:.1f}" r="2.6" class="pt"/>')
            out.append(f'<text x="{bx+BW/2}" y="{bb+14*TS:.1f}" class="xlab">{nm}</text>')
        if enz:
            a=x+W+6; b2=x+P_-(26 if NOENZ else 34); ay=bt+BH*0.42
            d=' stroke-dasharray="5 3"' if dash else ''
            out.append(f'<line x1="{a}" y1="{ay:.1f}" x2="{b2-6}" y2="{ay:.1f}" class="parr"{d} marker-end="url(#pah)"/>')
            parts=enz.split(' · ')
            lines=[enz] if len(parts)==1 else ([' · '.join(parts[:2]),' · '.join(parts[2:])] if len(parts)>2 else parts)
            if not NOENZ:
                for q,tt in enumerate(lines):
                    out.append(f'<text x="{(a+b2)/2}" y="{ay-9*TS-(len(lines)-1-q)*11*TS:.1f}" class="penz" text-anchor="middle">{esc(tt)}</text>')
H=100+3*ROW+10
out+=_leg
svg=f'''<svg id="figS11" viewBox="0 0 1180 {H}" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Pool and labelled fraction along each BCAA branch, shNT versus shBCAT1">
STYLEBLOCK
<defs><marker id="pah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" class="ahead"/></marker></defs>
<rect x="0" y="0" width="1180" height="{H}" class="figbg"/>
{chr(10).join(out)}
</svg>'''
# in BARE mode .lgt is used only by the panel-d key, so it carries its own size
_LGF=os.environ.get('DLEGF','15')
svg=svg.replace('STYLEBLOCK',_fs(STYLE if not BARE else STYLE.replace(
    '.lgt{font-family:var(--bd);font-size:10.5px','.lgt{font-family:var(--bd);font-size:%spx'%_LGF)))
open('b_s11.svg','w').write(svg); print('ok',H)
