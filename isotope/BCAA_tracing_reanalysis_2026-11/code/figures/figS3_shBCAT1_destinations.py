out=[]
def esc(s): return str(s).replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')
SC=2.05; BW=19
def node(x,yb,title,iso,a,sa,b,sb,tr,sig='',pct=None,nd=False,note=None,bars=True):
    out.append(f'<text x="{x}" y="{yb-96}" class="nname">{esc(title)}</text>')
    out.append(f'<text x="{x}" y="{yb-84}" class="niso">{esc(iso)}</text>')
    if bars: out.append(f'<line x1="{x-4}" y1="{yb}" x2="{x+64}" y2="{yb}" class="axis"/>')
    for dx,v,sd,kind in ([] if not bars else [(0,a,sa,'nt'),(BW+8,b,sb,'kd')]):
        h=max(v*SC,0.7); bx=x+dx
        cls=f'bar-{tr}'+(' kd' if kind=='kd' else '')
        out.append(f'<rect x="{bx}" y="{yb-h}" width="{BW}" height="{h}" class="{cls}"/>')
        e=sd*SC
        out.append(f'<line x1="{bx+BW/2}" y1="{yb-h-e}" x2="{bx+BW/2}" y2="{yb-h+min(e,h)}" class="ebar"/>')
        out.append(f'<line x1="{bx+BW/2-3.5}" y1="{yb-h-e}" x2="{bx+BW/2+3.5}" y2="{yb-h-e}" class="ebar"/>')
        lab=f'{v:.1f}' if v>=0.05 else '0'
        out.append(f'<text x="{bx+BW/2}" y="{yb-h-e-5}" class="bval{" nd" if nd else ""}">{lab}</text>')
    if pct is not None:
        cls='pct' if not nd else 'pct nd'
        out.append(f'<text x="{x+(BW*2+8)/2}" y="{yb+15}" class="{cls}">{esc(pct)}</text>')
    if sig: out.append(f'<text x="{x+(BW*2+8)/2}" y="{yb+27}" class="sig">{esc(sig)}</text>')
    if note: out.append(f'<text x="{x}" y="{yb+40}" class="nnote">{esc(note)}</text>')
def arrow(x1,y,x2,label=None,dash=False,bad=False):
    cls='arr bad' if bad else 'arr'
    d=' stroke-dasharray="4 3"' if dash else ''
    out.append(f'<line x1="{x1}" y1="{y}" x2="{x2}" y2="{y}" class="{cls}"{d} marker-end="url(#ah{"b" if bad else ""})"/>')
    if label: out.append(f'<text x="{(x1+x2)/2}" y="{y-7}" class="enz">{esc(label)}</text>')
def lane(y,label,sub,tr):
    out.append(f'<text x="16" y="{y}" class="lane t-{tr}">{esc(label)}<tspan class="lanesub" dx="10">{esc(sub)}</tspan></text>')
def band(y,h): out.append(f'<rect x="0" y="{y}" width="1180" height="{h}" rx="4" class="band"/>')
def nf(y,x1,x2): out.append(f'<line x1="{x1}" y1="{y-1.0*SC}" x2="{x2}" y2="{y-1.0*SC}" class="noise"/>')

# ============ ISOLEUCINE ============
Y=190; band(60,218); lane(50,'Isoleucine','— the gradient: loss grows with distance from entry','ile')
nf(Y,118,840)
node(128,Y,'C5-acyl-CoA','M+5  2-methylbutyryl',33.18,1.24,32.05,0.84,'ile',sig='n.s.',pct='97%',note='unchanged')
arrow(226,Y-40,306,'ACAT1')
node(316,Y,'Propionyl-CoA','M+3',21.61,1.77,16.09,0.83,'ile',sig='q = 0.003',pct='74%')
arrow(414,Y-40,494,'PCC · MMUT')
node(504,Y,'Succinyl-CoA','M+3',3.49,0.67,1.97,0.41,'ile',sig='q = 0.011',pct='56%')
arrow(602,Y-40,682,'ACAT1 → ACLY → HMGCS1',dash=True)
node(692,Y,'HMG-CoA cytosolic','M+2  via acetyl unit',2.49,0.23,0.63,0.43,'ile',sig='q = 0.001',pct='25%')
out.append(f'<text x="128" y="{Y+60}" class="gradnote">Knockdown leaves the entry pool untouched and takes progressively more out of each step downstream: 97 → 74 → 56 → 25%</text>')
out.append(f'<text x="880" y="{Y-104}" class="keyfig">succinyl ÷ propionyl, per replicate</text>')
out.append(f'<text x="880" y="{Y-86}" class="keyfig2">shNT      0.161 ± 0.026</text>')
out.append(f'<text x="880" y="{Y-70}" class="keyfig2">shBCAT1   0.123 ± 0.031   p = 0.072</text>')
out.append(f'<text x="880" y="{Y-50}" class="keyfig3">Knockdown lowers the converted</text>')
out.append(f'<text x="880" y="{Y-36}" class="keyfig3">fraction as well as the pool, in the</text>')
out.append(f'<text x="880" y="{Y-22}" class="keyfig3">same direction as K27M loss.</text>')

# ============ VALINE ============
Y=460; band(330,180); lane(320,'Valine','— entry falls by half, and still arrives nowhere','val')
nf(Y,118,760)
node(128,Y,'C4-acyl-CoA','M+4  isobutyryl',6.18,1.80,3.45,0.69,'val',sig='p = 0.024, q = 0.053',pct='56%')
arrow(226,Y-40,306,'ACAD8 → HIBADH')
node(316,Y,'MMSA','not measured',0,0,0,0,'val',nd=True,bars=False)
out.append(f'<rect x="316" y="{Y-62}" width="74" height="44" rx="5" class="ndbox"/>')
out.append(f'<text x="324" y="{Y-36}" class="nd-txt">no channel</text>')
arrow(404,Y-40,484,'ALDH6A1',bad=True)
node(494,Y,'Propionyl-CoA','M+3',0.65,0.15,0.68,0.49,'val',nd=True,pct='n.d.',note='both ≤ 1.0% noise ceiling')
arrow(592,Y-40,672,'PCC · MMUT',bad=True)
node(682,Y,'Succinyl-CoA','M+3',0.27,0.25,0.18,0.22,'val',nd=True,pct='n.d.')
out.append(f'<text x="880" y="{Y-80}" class="keyfig">Why valine entry moves but C5 does not</text>')
out.append(f'<text x="880" y="{Y-62}" class="keyfig3">The C4 channel also carries straight-chain</text>')
out.append(f'<text x="880" y="{Y-48}" class="keyfig3">butyryl-CoA, so its enrichment reports the</text>')
out.append(f'<text x="880" y="{Y-34}" class="keyfig3">valine share and can fall. The C5 channel is</text>')
out.append(f'<text x="880" y="{Y-20}" class="keyfig3">almost purely BCAA-derived, so it sits near</text>')
out.append(f'<text x="880" y="{Y-6}" class="keyfig3">the tracer ceiling whatever the flux.</text>')

# ============ LEUCINE ============
Y=690; band(560,186); lane(550,'Leucine','— same shape: entry flat, cytosolic acetyl halved','leu')
nf(Y,118,840)
node(128,Y,'C5-acyl-CoA','M+5  isovaleryl',24.13,1.46,24.45,2.87,'leu',sig='n.s.',pct='101%',note='unchanged')
arrow(226,Y-40,306,'IVD · MCC · AUH')
node(316,Y,'HMG-CoA mito','M+5',0.001,0.001,0.025,0.040,'leu',nd=True,pct='n.d.',note='absent in both arms')
arrow(414,Y-40,494,'HMGCL')
node(504,Y,'3HB-CoA','M+3  via acetoacetate',6.34,1.54,4.17,1.54,'leu',sig='p = 0.056',pct='66%')
arrow(602,Y-40,682,'ACLY → HMGCS1',dash=True)
node(692,Y,'HMG-CoA cytosolic','M+2  via acetyl unit',5.00,0.50,2.19,0.69,'leu',sig='q = 0.001',pct='44%')
out.append(f'<text x="880" y="{Y-80}" class="keyfig">Nitrogen readout (mean M+1)</text>')
out.append(f'<text x="880" y="{Y-62}" class="keyfig2">Leu  7.03% → 2.46%   35% retained</text>')
out.append(f'<text x="880" y="{Y-46}" class="keyfig2">Val  3.70% → 0.44%   12% retained</text>')
out.append(f'<text x="880" y="{Y-30}" class="keyfig2 dim">Ile  0.74% → 0.09%   (no ¹⁵N; noise)</text>')
out.append(f'<text x="880" y="{Y-10}" class="keyfig3">The ¹⁵N-tracer M+1 collapses on knockdown —</text>')
out.append(f'<text x="880" y="{Y+4}" class="keyfig3">BCAT1 catalyses the transamination itself.</text>')

svg=f'''<svg viewBox="0 0 1180 766" width="1180" height="766" role="img" aria-label="DIPGXIII shNT versus shBCAT1 carbon destinations for isoleucine, valine and leucine">
<defs>
<marker id="ah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" class="ahead"/></marker>
<marker id="ahb" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" class="aheadb"/></marker>
</defs>
{''.join(out)}
</svg>'''
open('svg3.txt','w').write(svg); print(len(svg))
