out=[]
def esc(s): return str(s).replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')
SC=70.0; BW=25; GAP=18
def node(x,yb,title,iso,tK,eK,lK,elK,tO,eO,lO,elO,fK,fO,pT,pL,pF,robust,note=None,ndlab=False):
    out.append(f'<text x="{x}" y="{yb-150}" class="nname">{esc(title)}</text>')
    out.append(f'<text x="{x}" y="{yb-138}" class="niso">{esc(iso)}</text>')
    out.append(f'<line x1="{x-5}" y1="{yb}" x2="{x+BW*2+GAP+8}" y2="{yb}" class="axis"/>')
    for dx,tot,et,lab,el,frac,kind in [(0,tK,eK,lK,elK,fK,'k'),(BW+GAP,tO,eO,lO,elO,fO,'o')]:
        bx=x+dx; H=tot*SC; L=lab*SC
        out.append(f'<rect x="{bx}" y="{yb-H}" width="{BW}" height="{H}" class="tot"/>')
        if L>0.5: out.append(f'<rect x="{bx}" y="{yb-L}" width="{BW}" height="{L}" class="lab"/>')
        out.append(f'<rect x="{bx}" y="{yb-H}" width="{BW}" height="{H}" class="outl"/>')
        e=et*SC
        out.append(f'<line x1="{bx+BW/2}" y1="{yb-H-e}" x2="{bx+BW/2}" y2="{yb-H}" class="ebar"/>')
        out.append(f'<line x1="{bx+BW/2-4.5}" y1="{yb-H-e}" x2="{bx+BW/2+4.5}" y2="{yb-H-e}" class="ebar"/>')
        out.append(f'<text x="{bx+BW/2}" y="{yb-H-e-5}" class="bval">{tot:.2f}</text>')
        out.append(f'<text x="{bx+BW/2}" y="{yb+13}" class="xlab">{"K27M" if kind=="k" else "KO"}</text>')
        cls='frac nd' if (ndlab and kind=='o') else 'frac'
        out.append(f'<text x="{bx+BW/2}" y="{yb+25}" class="{cls}">{frac:.2f}%</text>')
    out.append(f'<text x="{x}" y="{yb+41}" class="pv">pool        p = {pT:.4f}</text>')
    out.append(f'<text x="{x}" y="{yb+52}" class="pv">labelled    p = {pL:.4f}</text>')
    pfs=('%.4f'%pF) if pF>=0.0001 else ('%.0e'%pF)
    out.append(f'<text x="{x}" y="{yb+63}" class="pv">enrichment  p = {pfs}</text>')
    cls='tag ok' if robust else 'tag warn'
    out.append(f'<text x="{x}" y="{yb+77}" class="{cls}">{"label robust to loading" if robust else "loading-dependent"}</text>')
    if note: out.append(f'<text x="{x}" y="{yb+89}" class="nnote">{esc(note)}</text>')
def arrow(x1,y,x2,label=None,dash=False):
    d=' stroke-dasharray="4 3"' if dash else ''
    out.append(f'<line x1="{x1}" y1="{y}" x2="{x2}" y2="{y}" class="arr"{d} marker-end="url(#ah)"/>')
    if label: out.append(f'<text x="{(x1+x2)/2}" y="{y-7}" class="enz">{esc(label)}</text>')

Y=235
out.append('<rect x="0" y="40" width="1180" height="300" rx="4" class="band"/>')
out.append('<text x="16" y="30" class="lane t-ile">Isoleucine in HPLM<tspan class="lanesub" dx="10">— DIPGXIII K27M vs KO, physiological medium</tspan></text>')
node(120,Y,'C5-acyl-CoA','M+5  2-methylbutyryl',1.0,0.0625,0.1582,0.0119,1.5438,0.0972,0.2438,0.0168,15.78,15.77,0.0023,0.0040,0.9816,False,note='entry enrichment identical')
arrow(232,Y-60,308,'ACAT1')
node(320,Y,'Propionyl-CoA','M+3',1.0,0.0965,0.0710,0.0087,0.5046,0.0455,0.0081,0.0021,7.04,1.71,0.0040,0.0014,0.00003,True,note='4.1× enrichment difference')
arrow(432,Y-60,508,'PCC · MMUT')
node(520,Y,'Succinyl-CoA','M+3',1.0,0.1027,0.0104,0.0014,0.6441,0.1252,0.0023,0.0005,1.06,0.39,0.0604,0.0023,0.0033,False,note='label robust, pool n.s.')
arrow(632,Y-60,708,'→ cytosol',dash=True)
node(720,Y,'HMG-CoA cytosolic','M+2',1.0,0.1453,0.0024,0.0010,0.2338,0.0186,0.0000,0.0000,0.21,0.00,0.0058,0.0716,0.0752,False,note='both arms at the noise floor',ndlab=True)

out.append(f'<text x="900" y="{Y-150}" class="keyfig">The cleanest version of the result</text>')
out.append(f'<text x="900" y="{Y-132}" class="keyfig3">Entry enrichment is the same to two decimals —</text>')
out.append(f'<text x="900" y="{Y-118}" class="keyfig3">15.78% vs 15.77%, p = 0.98. Identical isoleucine</text>')
out.append(f'<text x="900" y="{Y-104}" class="keyfig3">input, yet propionyl-CoA enrichment differs 4.1×.</text>')
out.append(f'<text x="900" y="{Y-90}" class="keyfig3">The K27M effect is downstream of the C5 ester,</text>')
out.append(f'<text x="900" y="{Y-76}" class="keyfig3">and here it needs no ceiling argument at all.</text>')
out.append(f'<text x="900" y="{Y-50}" class="keyfig">Loading check — free CoASH</text>')
out.append(f'<text x="900" y="{Y-32}" class="keyfig2">K27M-HPLM   2,866,732 ± 592,185</text>')
out.append(f'<text x="900" y="{Y-17}" class="keyfig2">KO-HPLM     1,003,376 ± 275,910</text>')
out.append(f'<text x="900" y="{Y-2}" class="keyfig2">KO / K27M = 0.35    p = 0.0009</text>')
out.append(f'<text x="900" y="{Y+20}" class="keyfig3">KO samples carry ~3× less free CoA, so the</text>')
out.append(f'<text x="900" y="{Y+34}" class="keyfig3">pool axis is confounded here too. Dividing by</text>')
out.append(f'<text x="900" y="{Y+48}" class="keyfig3">CoASH turns every pool ratio above 1.0 except</text>')
out.append(f'<text x="900" y="{Y+62}" class="keyfig3">HMG-CoA. Only the enrichment row is immune.</text>')

svg=f'''<svg viewBox="0 0 1180 360" width="1180" height="360" role="img" aria-label="Isoleucine branch in HPLM, DIPGXIII K27M versus KO: pool abundance, labelled amount and enrichment at four nodes">
<defs><marker id="ah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" class="ahead"/></marker></defs>
{''.join(out)}
</svg>'''
open('svg6.txt','w').write(svg); print(len(svg))
