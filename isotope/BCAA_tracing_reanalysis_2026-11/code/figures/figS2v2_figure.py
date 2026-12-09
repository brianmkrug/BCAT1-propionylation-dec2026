# Fig S2 v2, reformatted: white ground, framed plots, K27M red / KO blue,
# white replicate points, SEM error bars, p values above each comparison.
import json, math
out=[]
def esc(s): return str(s).replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')

# ===================== PANEL a : atom map =====================
DX=21.0; DY=17.0; R=7.2; LAST=[0.0]
def mol(cx,cy,atoms,bonds,tr,name,sub=None,nums=None,coa=False):
    xs=[cx+a[0]*DX for a in atoms]; ys=[cy+a[1]*DY for a in atoms]
    off=-(max(xs)-min(xs))/2; xs=[x+off for x in xs]
    for i,j in bonds:
        out.append(f'<line x1="{xs[i]:.1f}" y1="{ys[i]:.1f}" x2="{xs[j]:.1f}" y2="{ys[j]:.1f}" class="bond"/>')
    for k,(a,x,y) in enumerate(zip(atoms,xs,ys)):
        out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{R}" class="{f"atom-{tr}" if a[2]=="f" else "atom-open"}"/>')
        if nums and k<len(nums) and nums[k]:
            out.append(f'<text x="{x:.1f}" y="{y+2.6:.1f}" class="anum {"on" if a[2]=="f" else "off"}">{nums[k]}</text>')
    if coa: out.append(f'<text x="{min(xs)-R-4:.1f}" y="{ys[0]+3:.1f}" class="coa">CoAS</text>')
    yt=max(ys)+R+13
    out.append(f'<text x="{cx:.1f}" y="{yt:.1f}" class="molname">{esc(name)}</text>')
    if sub: out.append(f'<text x="{cx:.1f}" y="{yt+12:.1f}" class="molsub">{esc(sub)}</text>')
    LAST[0]=yt+(12 if sub else 0); return LAST[0]
def step(cx,nextY,lab=None,lab2=None,co2out=None,co2in_=None,side=-1,bot=None):
    y1=(bot if bot is not None else LAST[0])+9; y2=nextY-32; ym=(y1+y2)/2
    out.append(f'<line x1="{cx}" y1="{y1:.1f}" x2="{cx}" y2="{y2-6:.1f}" class="parr" marker-end="url(#pah)"/>')
    if lab:  out.append(f'<text x="{cx+9}" y="{ym-4:.1f}" class="penz">{esc(lab)}</text>')
    if lab2: out.append(f'<text x="{cx+9}" y="{ym+7:.1f}" class="penz2">{esc(lab2)}</text>')
    if co2out is not None:
        x=cx+side*58
        out.append(f'<path d="M {cx+side*7} {ym:.1f} Q {cx+side*30} {ym:.1f} {x+side*9} {ym:.1f}" class="parr thin" marker-end="url(#pah)"/>')
        out.append(f'<circle cx="{x-side*2}" cy="{ym:.1f}" r="5.6" class="atom-co2"/>')
        out.append(f'<text x="{x-side*2}" y="{ym-11:.1f}" class="co2t">CO₂</text>')
        out.append(f'<text x="{x-side*2}" y="{ym+16:.1f}" class="co2n">{co2out}</text>')
    if co2in_:
        x=cx+side*58
        out.append(f'<path d="M {x:.1f} {ym:.1f} Q {cx+side*30} {ym:.1f} {cx+side*10} {ym:.1f}" class="parr thin" marker-end="url(#pah)"/>')
        out.append(f'<circle cx="{x+side*4}" cy="{ym:.1f}" r="5.6" class="atom-open"/>')
        out.append(f'<text x="{x+side*4}" y="{ym-11:.1f}" class="co2t">CO₂</text>')
        out.append(f'<text x="{x+side*4}" y="{ym+16:.1f}" class="co2n">fixed</text>')

out.append('<rect x="0" y="0" width="1180" height="1400" class="figbg"/>')
Y1,Y2,Y3,Y4,Y5=106,228,350,472,594
out.append('<rect x="14" y="50" width="1152" height="624" rx="3" class="frame"/>')
out.append('<text x="16" y="30" class="palab">a</text>')
out.append('<text x="38" y="30" class="sec">Carbon fate of the three BCAAs</text>')
out.append('<text x="38" y="44" class="credit">Layout after Green et al., Nat Chem Biol 2016;12:15–21, Fig 2a; extended to the BCAT1 step and onward to succinyl-CoA.</text>')
CX=[212,590,968]
for cx in CX[1:]:
    out.append(f'<line x1="{cx-189}" y1="56" x2="{cx-189}" y2="640" class="coldiv"/>')
# valine
cx=CX[0]
out.append(f'<text x="{cx}" y="76" class="aatitle t-val">L-Valine<tspan class="aasub" dx="8">5 C</tspan></text>')
mol(cx,Y1,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(3,-0.85,'f'),(3,0.85,'f')],[(0,1),(1,2),(2,3),(2,4)],'val',
    'HOOC–CH(NH₂)–CH(CH₃)₂',None,nums=['1','2','3','4','5'])
step(cx,Y2,'BCAT1','then BCKDH',co2out='= C1')
mol(cx,Y2,[(0,0,'f'),(1,0,'f'),(2,-0.85,'f'),(2,0.85,'f')],[(0,1),(1,2),(1,3)],'val',
    'Isobutyryl-CoA','M+4',nums=['2','3','4','5'],coa=True)
step(cx,Y3,'ACAD8 · ECHS1','HIBCH · HIBADH')
mol(cx,Y3,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(1,0.85,'f')],[(0,1),(1,2),(1,3)],'val',
    'Methylmalonate semialdehyde',None,nums=['4','3','2','5'])
step(cx,Y4,'ALDH6A1',co2out='= C2')
mol(cx,Y4,[(0,0,'f'),(1,0,'f'),(2,0,'f')],[(0,1),(1,2)],'val','Propionyl-CoA','M+3',nums=['4','3','5'],coa=True)
step(cx,Y5,'PCC · MCEE · MMUT',co2in_=True)
mol(cx,Y5,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(3,0,'o')],[(0,1),(1,2),(2,3)],'val','Succinyl-CoA','M+3',coa=True)
# isoleucine
cx=CX[1]
out.append(f'<text x="{cx}" y="76" class="aatitle t-ile">L-Isoleucine<tspan class="aasub" dx="8">6 C</tspan></text>')
mol(cx,Y1,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(3,0,'f'),(4,0,'f'),(2,0.95,'f')],[(0,1),(1,2),(2,3),(3,4),(2,5)],'ile',
    'HOOC–CH(NH₂)–CH(CH₃)–CH₂–CH₃',None,nums=['1','2','3','4','5','6'])
step(cx,Y2,'BCAT1','then BCKDH',co2out='= C1')
mol(cx,Y2,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(3,0,'f'),(1,0.95,'f')],[(0,1),(1,2),(2,3),(1,4)],'ile',
    '2-Methylbutyryl-CoA','M+5',nums=['2','3','4','5','6'],coa=True)
step(cx,Y3,'ACADSB · ECHS1','MHBD')
mol(cx,Y3,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(3,0,'f'),(1,0.95,'f')],[(0,1),(1,2),(2,3),(1,4)],'ile',
    '2-Methylacetoacetyl-CoA',None,nums=['2','3','4','5','6'],coa=True)
out.append(f'<line x1="{cx-7}" y1="{Y3-20}" x2="{cx+7}" y2="{Y3+24}" class="scissor"/>')
step(cx,Y4,'ACAT1')
b=mol(cx-78,Y4,[(0,0,'f'),(1,0,'f'),(2,0,'f')],[(0,1),(1,2)],'ile','Propionyl-CoA','M+3',nums=['2','3','6'],coa=True)
mol(cx+86,Y4,[(0,0,'f'),(1,0,'f')],[(0,1)],'ile','Acetyl-CoA','M+2',nums=['4','5'],coa=True)
step(cx-78,Y5,'PCC · MMUT',co2in_=True,side=-1,bot=b)
mol(cx-78,Y5,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(3,0,'o')],[(0,1),(1,2),(2,3)],'ile','Succinyl-CoA','M+3',coa=True)
# leucine
cx=CX[2]
out.append(f'<text x="{cx}" y="76" class="aatitle t-leu">L-Leucine<tspan class="aasub" dx="8">6 C</tspan></text>')
mol(cx,Y1,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(3,0,'f'),(4,-0.85,'f'),(4,0.85,'f')],[(0,1),(1,2),(2,3),(3,4),(3,5)],'leu',
    'HOOC–CH(NH₂)–CH₂–CH(CH₃)₂',None,nums=['1','2','3','4','5','6'])
step(cx,Y2,'BCAT1','then BCKDH',co2out='= C1')
mol(cx,Y2,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(3,-0.85,'f'),(3,0.85,'f')],[(0,1),(1,2),(2,3),(2,4)],'leu',
    'Isovaleryl-CoA','M+5',nums=['2','3','4','5','6'],coa=True)
step(cx,Y3,'IVD · MCC','AUH',co2in_=True,side=-1)
mol(cx,Y3,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(3,0,'f'),(4,0,'o'),(2,0.95,'f')],[(0,1),(1,2),(2,3),(3,4),(2,5)],'leu',
    'HMG-CoA','M+5 of 6',nums=['2','3','4','6','','5'],coa=True)
out.append(f'<line x1="{cx-17}" y1="{Y3-20}" x2="{cx-3}" y2="{Y3+24}" class="scissor"/>')
step(cx,Y4,'HMGCL')
mol(cx-92,Y4,[(0,0,'f'),(1,0,'f')],[(0,1)],'leu','Acetyl-CoA','M+2',nums=['2','3'],coa=True)
b=mol(cx+74,Y4,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(3,0,'o')],[(0,1),(1,2),(2,3)],'leu','Acetoacetate','M+3 of 4',nums=['5','4','6',''])
step(cx+74,Y5,'thiolysis',bot=b)
mol(cx+30,Y5,[(0,0,'f'),(1,0,'f')],[(0,1)],'leu','Acetyl-CoA','M+2',nums=['5','4'],coa=True)
mol(cx+134,Y5,[(0,0,'f'),(1,0,'o')],[(0,1)],'leu','Acetyl-CoA','M+1',nums=['6',''],coa=True)
# legend for panel a
lx=44; ly=660
for dx,cls,t in [(0,'atom-ile','tracer carbon (colour = branch)'),(215,'atom-open','CO₂-derived (unlabelled)'),(450,'atom-co2','lost as CO₂')]:
    out.append(f'<circle cx="{lx+dx}" cy="{ly-3.5}" r="6" class="{cls}"/>')
    out.append(f'<text x="{lx+dx+11}" y="{ly}" class="lgt">{t}</text>')
out.append(f'<text x="{lx+600}" y="{ly}" class="lgt">numbers inside circles = position in the parent amino acid</text>')

# ===================== PANEL b : quantified =====================
D=json.load(open('nodes16.json'))
def pfmt(p):
    if p!=p: return None
    if p<1e-4: return 'p &lt; 0.0001'
    if p<1e-3: return f'p = {p:.4f}'
    return f'p = {p:.3f}'
def nice(v):
    if v<=0: return 1.0
    e=10**math.floor(math.log10(v)); f=v/e
    for c in (1,1.5,2,2.5,3,4,5,6,8,10):
        if f<=c: return c*e
    return 10*e
W=162; P=228; X0=74; BH=140
OFFB=700
# one linear axis for every panel in the figure
GMAX=max(v for L in D for n in L['nodes'] if not n.get('none')
           for g in n['groups'].values() for s_ in ('k','o')
           for v in g[s_]['pts']+[g[s_]['m']+g[s_]['sem']])
TOPV=nice(GMAX*1.06)
out.append('<text x="16" y="%d" class="palab">b</text>'%(OFFB+16))
out.append('<text x="38" y="%d" class="sec">Enrichment at each node, K27M vs KO<tspan class="secsub" dx="10">one linear scale for every panel · 240312 (Ile, Val) · 240911 (Leu) · n = 5 · Welch\'s t-test</tspan></text>'%(OFFB+16))
kx=946; ky=OFFB+14
for dx,cls,t in [(0,'bar-k','K27M'),(86,'bar-o','KO')]:
    out.append(f'<rect x="{kx+dx}" y="{ky-9}" width="13" height="11" class="{cls}"/>')
    out.append(f'<text x="{kx+dx+18}" y="{ky}" class="lgt">{t}</text>')
SLOTS=[(16,'DIPG13','k'),(44,'DIPG13','o'),(94,'BT245','k'),(122,'BT245','o')]
BW=24
for li,L in enumerate(D):
    laneY=OFFB+44+li*222
    bt=laneY+40; bb=bt+BH
    S=BH/TOPV
    def Y(v):
        return bb-max(v,0.0)*S
    out.append(f'<text x="16" y="{laneY+12}" class="lane t-{L["tr"]}">{L["lane"]}</text>')
    out.append(f'<text x="24" y="{(bt+bb)/2:.1f}" class="ylab" transform="rotate(-90 24 {(bt+bb)/2:.1f})">Enrichment (%)</text>')
    for ni,n in enumerate(L['nodes']):
        x=X0+ni*P
        out.append(f'<text x="{x+W/2}" y="{bt-28}" class="ntitle">{esc(n["title"])}</text>')
        out.append(f'<text x="{x+W/2}" y="{bt-16}" class="niso">{esc(n["iso"])}</text>')
        out.append(f'<rect x="{x}" y="{bt}" width="{W}" height="{BH}" class="frame"/>')
        STEP=TOPV/5
        for k in range(6):
            v=STEP*k; yy=Y(v)
            out.append(f'<line x1="{x-4}" y1="{yy:.1f}" x2="{x}" y2="{yy:.1f}" class="tick"/>')
            if ni==0:
                out.append(f'<text x="{x-7}" y="{yy+3.4:.1f}" class="tlab">{v:g}</text>')
        if n.get('none'):
            out.append(f'<text x="{x+W/2}" y="{bt+BH/2+4}" class="nd">—</text>')
            continue
        if n.get('noise'):
            ny=Y(n['noise'])
            out.append(f'<line x1="{x+1}" y1="{ny:.1f}" x2="{x+W-1}" y2="{ny:.1f}" class="noise"/>')
        for dx,line,gk in SLOTS:
            g=n['groups'][line][gk]; bx=x+dx; m=g['m']; e=g['sem']
            ytop=Y(m)
            out.append(f'<rect x="{bx}" y="{ytop:.1f}" width="{BW}" height="{max(bb-ytop,0):.1f}" class="bar-{gk}"/>')
            yhi=Y(m+e); ylo=min(Y(max(m-e,0)),bb)
            out.append(f'<line x1="{bx+BW/2}" y1="{yhi:.1f}" x2="{bx+BW/2}" y2="{ylo:.1f}" class="ebar"/>')
            out.append(f'<line x1="{bx+BW/2-4}" y1="{yhi:.1f}" x2="{bx+BW/2+4}" y2="{yhi:.1f}" class="ebar"/>')
            for j,v in enumerate(g['pts']):
                out.append(f'<circle cx="{bx+BW/2+(j-2)*4.2:.1f}" cy="{Y(v):.1f}" r="2.4" class="pt"/>')
            out.append(f'<text x="{bx+BW/2}" y="{bb+13}" class="xlab">{"K27M" if gk=="k" else "KO"}</text>')
        for gx,line,nm in [(x+44,'DIPG13','DIPGXIII'),(x+122,'BT245','BT245')]:
            out.append(f'<text x="{gx}" y="{bb+27}" class="glab">{nm}</text>')
            pp=pfmt(n['groups'][line]['p'])
            if pp:
                cls='pv' if n['groups'][line]['p']<0.05 else 'pv ns'
                out.append(f'<text x="{gx}" y="{bt-4}" class="{cls}">{pp}</text>')
        if n.get('enz'):
            a=x+W+6; bx2=x+P-6; ay=bt+BH*0.46
            dash=' stroke-dasharray="5 3"' if n.get('dash') else ''
            out.append(f'<line x1="{a}" y1="{ay:.1f}" x2="{bx2-6}" y2="{ay:.1f}" class="parr"{dash} marker-end="url(#pah)"/>')
            parts=n['enz'].split(' · ')
            if len(parts)<=2: lines=[' · '.join(parts)] if len(' · '.join(parts))<=10 else parts
            else: lines=[' · '.join(parts[:2]),' · '.join(parts[2:])]
            for k,t in enumerate(lines):
                out.append(f'<text x="{(a+bx2)/2}" y="{ay-8-(len(lines)-1-k)*11:.1f}" class="penz" text-anchor="middle">{esc(t)}</text>')
H=OFFB+44+2*222+40+BH+42
svg=f'''<svg viewBox="0 0 1180 {H}" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="BCAA carbon atom map and quantified three-branch enrichment">
<defs><marker id="pah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" class="ahead"/></marker></defs>
{chr(10).join(out)}
</svg>'''
svg=svg.replace('height="1400" class="figbg"',f'height="{H}" class="figbg"')
open('svg2v2.txt','w').write(svg); print('ok',H)
