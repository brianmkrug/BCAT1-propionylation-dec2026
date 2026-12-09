out=[]
def esc(s): return str(s).replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')
SC=92.0; BW=23; GAP=11
def node(x,yb,title,iso,tNT,eNT,lNT,elNT,tKD,eKD,lKD,elKD,fNT,fKD,pT,pL,tr,robust,note=None):
    out.append(f'<text x="{x}" y="{yb-144}" class="nname">{esc(title)}</text>')
    out.append(f'<text x="{x}" y="{yb-132}" class="niso">{esc(iso)}</text>')
    out.append(f'<line x1="{x-4}" y1="{yb}" x2="{x+BW*2+GAP+6}" y2="{yb}" class="axis"/>')
    for dx,tot,et,lab,el,frac,kind in [(0,tNT,eNT,lNT,elNT,fNT,'nt'),(BW+GAP,tKD,eKD,lKD,elKD,fKD,'kd')]:
        bx=x+dx; H=tot*SC; L=lab*SC
        out.append(f'<rect x="{bx}" y="{yb-H}" width="{BW}" height="{H}" class="tot-{tr}"/>')
        if L>0.4: out.append(f'<rect x="{bx}" y="{yb-L}" width="{BW}" height="{L}" class="lab-{tr}"/>')
        out.append(f'<rect x="{bx}" y="{yb-H}" width="{BW}" height="{H}" class="outl-{tr}"/>')
        e=et*SC
        out.append(f'<line x1="{bx+BW/2}" y1="{yb-H-e}" x2="{bx+BW/2}" y2="{yb-H}" class="ebar"/>')
        out.append(f'<line x1="{bx+BW/2-4}" y1="{yb-H-e}" x2="{bx+BW/2+4}" y2="{yb-H-e}" class="ebar"/>')
        out.append(f'<text x="{bx+BW/2}" y="{yb-H-e-5}" class="bval">{tot:.2f}</text>')
        out.append(f'<text x="{bx+BW/2}" y="{yb+12}" class="xlab">{"shNT" if kind=="nt" else "shBCAT1"}</text>')
        out.append(f'<text x="{bx+BW/2}" y="{yb+23}" class="frac">{frac:.1f}%</text>')
    cx=x+(BW*2+GAP)/2
    out.append(f'<text x="{x}" y="{yb+38}" class="pv">total  p = {pT:.3f}</text>')
    out.append(f'<text x="{x}" y="{yb+49}" class="pv">labelled  p = {pL:.3f}</text>')
    cls='tag ok' if robust else 'tag warn'
    txt='robust to loading' if robust else 'loading-dependent'
    out.append(f'<text x="{x}" y="{yb+62}" class="{cls}">{esc(txt)}</text>')
    if note: out.append(f'<text x="{x}" y="{yb+74}" class="nnote">{esc(note)}</text>')
def arrow(x1,y,x2,label=None,dash=False,bad=False):
    cls='arr bad' if bad else 'arr'
    d=' stroke-dasharray="4 3"' if dash else ''
    out.append(f'<line x1="{x1}" y1="{y}" x2="{x2}" y2="{y}" class="{cls}"{d} marker-end="url(#ah{"b" if bad else ""})"/>')
    if label: out.append(f'<text x="{(x1+x2)/2}" y="{y-7}" class="enz">{esc(label)}</text>')
def lane(y,label,sub,tr): out.append(f'<text x="16" y="{y}" class="lane t-{tr}">{esc(label)}<tspan class="lanesub" dx="10">{esc(sub)}</tspan></text>')
def band(y,h): out.append(f'<rect x="0" y="{y}" width="1180" height="{h}" rx="4" class="band"/>')

# ---------- ISOLEUCINE ----------
Y=250; band(85,268); lane(75,'Isoleucine','— pool and label both fall; only propionyl-CoA survives renormalisation','ile')
node(128,Y,'C5-acyl-CoA','M+5  2-methylbutyryl',1.000,0.1045,0.3335,0.0395,0.2439,0.0333,0.0781,0.0105,33.2,32.0,0.0012,0.0021,'ile',False)
arrow(238,Y-70,300,'ACAT1')
node(316,Y,'Propionyl-CoA','M+3',1.000,0.1241,0.2136,0.0239,0.1475,0.0121,0.0239,0.0024,21.6,16.1,0.0022,0.0013,'ile',True)
arrow(426,Y-70,488,'PCC · MMUT')
node(504,Y,'Succinyl-CoA','M+3',1.000,0.0780,0.0341,0.0021,0.2967,0.0506,0.0057,0.0010,3.5,2.0,0.0001,0.00004,'ile',False,note='label robust, pool is not')
arrow(614,Y-70,676,'→ cytosol',dash=True)
node(692,Y,'HMG-CoA cytosolic','M+2',1.000,0.1266,0.0249,0.0033,0.2481,0.0199,0.0017,0.0006,2.5,0.6,0.0036,0.0018,'ile',False,note='label robust, pool is not')

# loading panel
out.append(f'<text x="880" y="{Y-128}" class="keyfig">Loading check — free CoASH</text>')
out.append(f'<text x="880" y="{Y-110}" class="keyfig2">Ile tracer   shBCAT1 / shNT = 0.196</text>')
out.append(f'<text x="880" y="{Y-94}" class="keyfig2">Val tracer   shBCAT1 / shNT = 0.253</text>')
out.append(f'<text x="880" y="{Y-78}" class="keyfig2">Leu tracer   shBCAT1 / shNT = 0.171</text>')
out.append(f'<text x="880" y="{Y-60}" class="keyfig3">Free CoA is 4–6× lower in the knockdown</text>')
out.append(f'<text x="880" y="{Y-46}" class="keyfig3">samples, so the apparent fall in every</text>')
out.append(f'<text x="880" y="{Y-32}" class="keyfig3">pool is partly a loading effect. Nodes</text>')
out.append(f'<text x="880" y="{Y-18}" class="keyfig3">marked amber reverse direction when</text>')
out.append(f'<text x="880" y="{Y-4}" class="keyfig3">abundance is divided by CoASH.</text>')
out.append(f'<text x="880" y="{Y+20}" class="keyfig">What survives either way</text>')
out.append(f'<text x="880" y="{Y+38}" class="keyfig3">Propionyl-CoA pool ↓ · labelled propionyl-,</text>')
out.append(f'<text x="880" y="{Y+52}" class="keyfig3">succinyl-, HMG- and 3HB-CoA all ↓</text>')

# ---------- VALINE ----------
Y=600; band(435,268); lane(425,'Valine','— pool falls, label was never there','val')
node(128,Y,'C4-acyl-CoA','M+4  isobutyryl',1.000,0.0648,0.0601,0.0056,0.5596,0.0320,0.0192,0.0017,6.2,3.5,0.0010,0.0011,'val',False)
arrow(238,Y-70,300,'ACAD8 → HIBADH')
out.append(f'<rect x="316" y="{Y-95}" width="76" height="44" rx="5" class="ndbox"/>')
out.append(f'<text x="325" y="{Y-68}" class="nd-txt">no channel</text>')
out.append(f'<text x="316" y="{Y-144}" class="nname">MMSA</text>')
arrow(404,Y-70,466,'ALDH6A1',bad=True)
node(504,Y,'Propionyl-CoA','M+3',1.000,0.1536,0.0064,0.0011,0.2108,0.0252,0.0014,0.0004,0.6,0.7,0.0062,0.0061,'val',True,note='labelled bar is at the noise floor')
arrow(614,Y-70,676,'PCC · MMUT',bad=True)
node(692,Y,'Succinyl-CoA','M+3',1.000,0.2122,0.0031,0.0014,0.5441,0.0604,0.0009,0.0005,0.3,0.2,0.0980,0.1922,'val',False,note='labelled bar is at the noise floor')
out.append(f'<text x="880" y="{Y-104}" class="keyfig">Reading the valine lane</text>')
out.append(f'<text x="880" y="{Y-86}" class="keyfig3">The shaded fraction is negligible at every</text>')
out.append(f'<text x="880" y="{Y-72}" class="keyfig3">node past the C4 ester, in both arms. The</text>')
out.append(f'<text x="880" y="{Y-58}" class="keyfig3">bars move, but nothing that moves is</text>')
out.append(f'<text x="880" y="{Y-44}" class="keyfig3">valine-derived — so this lane is evidence</text>')
out.append(f'<text x="880" y="{Y-30}" class="keyfig3">of absence, not of a flux change.</text>')

# ---------- LEUCINE ----------
Y=950; band(785,268); lane(775,'Leucine','— ketogenic arm falls hardest','leu')
node(128,Y,'C5-acyl-CoA','M+5  isovaleryl',1.000,0.1060,0.2389,0.0204,0.4111,0.0417,0.1021,0.0152,24.1,24.5,0.0032,0.0009,'leu',False)
arrow(238,Y-70,300,'IVD · MCC · AUH')
node(316,Y,'3HB-CoA','M+3  via acetoacetate',1.000,0.0995,0.0637,0.0102,0.1125,0.0102,0.0045,0.0005,6.3,4.2,0.0008,0.0044,'leu',True)
arrow(426,Y-70,488,'→ cytosol',dash=True)
node(504,Y,'HMG-CoA cytosolic','M+2',1.000,0.1790,0.0492,0.0082,0.2338,0.0464,0.0056,0.0020,5.0,2.2,0.0110,0.0048,'leu',False,note='label robust, pool is not')
out.append(f'<text x="700" y="{Y-104}" class="keyfig">Mitochondrial HMG-CoA is not shown</text>')
out.append(f'<text x="700" y="{Y-86}" class="keyfig3">M+5 is 0.00% in shNT and 0.03% in shBCAT1 —</text>')
out.append(f'<text x="700" y="{Y-72}" class="keyfig3">there is no labelled pool to stack.</text>')
out.append(f'<text x="700" y="{Y-48}" class="keyfig">3HB-CoA is the strongest single result</text>')
out.append(f'<text x="700" y="{Y-30}" class="keyfig3">Pool falls to 11% and the labelled portion to 7%,</text>')
out.append(f'<text x="700" y="{Y-16}" class="keyfig3">and both survive CoASH normalisation (0.66 and</text>')
out.append(f'<text x="700" y="{Y-2}" class="keyfig3">0.44). Leucine’s ketogenic exit is BCAT1-gated.</text>')

svg=f'''<svg viewBox="0 0 1180 1066" width="1180" height="1066" role="img" aria-label="Stacked abundance and labelled fraction along the isoleucine, valine and leucine paths in shNT versus shBCAT1 DIPGXIII">
<defs>
<marker id="ah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" class="ahead"/></marker>
<marker id="ahb" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" class="aheadb"/></marker>
</defs>
{''.join(out)}
</svg>'''
open('svg4.txt','w').write(svg); print(len(svg))
