out=[]
def esc(s): return str(s).replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')
SC=1.62; BH=75; BW=14
def node(x,ybase,title,iso,kD,kDs,oD,oDs,kB,oB,tr,sig='',nd=False,note=None):
    """paired bars: DIPGXIII K27M vs KO (solid), BT245 pair (ghost)"""
    out.append(f'<text x="{x}" y="{ybase-BH-30}" class="nname">{esc(title)}</text>')
    out.append(f'<text x="{x}" y="{ybase-BH-18}" class="niso">{esc(iso)}</text>')
    # axis baseline
    out.append(f'<line x1="{x-3}" y1="{ybase}" x2="{x+100}" y2="{ybase}" class="axis"/>')
    pairs=[(0,kD,kDs,'k','DIPGXIII',13),(BW+9,oD,oDs,'o','DIPGXIII',0),(BW*2+28,kB,None,'kb','BT245',13),(BW*3+37,oB,None,'ob','BT245',0)]
    for dx,v,sd,kind,grp,ddy in pairs:
        if v is None: continue
        h=max(v*SC,0.6); bx=x+dx
        cls={'k':f'bar-{tr}','o':f'bar-{tr} ko','kb':f'bar-{tr} ghost','ob':f'bar-{tr} ko ghost'}[kind]
        out.append(f'<rect x="{bx}" y="{ybase-h}" width="{BW}" height="{h}" class="{cls}"/>')
        if sd:
            e=sd*SC
            out.append(f'<line x1="{bx+BW/2}" y1="{ybase-h-e}" x2="{bx+BW/2}" y2="{ybase-h+min(e,h)}" class="ebar"/>')
            out.append(f'<line x1="{bx+BW/2-3}" y1="{ybase-h-e}" x2="{bx+BW/2+3}" y2="{ybase-h-e}" class="ebar"/>')
        lab=f'{v:.1f}' if v>=0.1 else '0'
        ly=ybase-h-((sd*SC+5) if sd else 4)-ddy
        out.append(f'<text x="{bx+BW/2}" y="{ly}" class="bval{" nd" if nd else ""}">{lab}</text>')
    if sig:
        out.append(f'<text x="{x+16}" y="{ybase+13}" class="sig">{esc(sig)}</text>')
    if note:
        out.append(f'<text x="{x}" y="{ybase+(26 if sig else 14)}" class="nnote">{esc(note)}</text>')
def arrow(x1,y,x2,label=None,dash=False,bad=False):
    cls='arr bad' if bad else 'arr'
    d=' stroke-dasharray="4 3"' if dash else ''
    out.append(f'<line x1="{x1}" y1="{y}" x2="{x2}" y2="{y}" class="{cls}"{d} marker-end="url(#ah{"b" if bad else ""})"/>')
    if label: out.append(f'<text x="{(x1+x2)/2}" y="{y-7}" class="enz">{esc(label)}</text>')
def lane(y,label,sub,tr):
    out.append(f'<text x="16" y="{y}" class="lane t-{tr}">{esc(label)}<tspan class="lanesub" dx="10">{esc(sub)}</tspan></text>')
def band(y,h): out.append(f'<rect x="0" y="{y}" width="1180" height="{h}" rx="4" class="band"/>')
def nf(y,x1,x2):
    out.append(f'<line x1="{x1}" y1="{y-1.0*SC}" x2="{x2}" y2="{y-1.0*SC}" class="noise"/>')

# ---------------- ISOLEUCINE ----------------
Y=172; band(42,196); lane(32,'Isoleucine','— the only branch that reaches propionyl-CoA','ile')
nf(Y,120,1140)
node(130,Y,'C5-acyl-CoA','M+5  2-methylbutyryl',33.3,4.1,29.0,2.0,43.6,37.9,'ile',sig='n.s. | *',note='lab-supplied; channel unreliable (§5)')
arrow(240,Y-36,330,'ACAT1')
node(345,Y,'Propionyl-CoA','M+3',21.4,1.8,14.6,1.6,26.7,11.8,'ile',sig='*** | ***',note='K27M > KO in 4/4 comparisons')
arrow(455,Y-36,545,'PCC · MMUT')
node(560,Y,'Succinyl-CoA','M+3',3.34,0.55,0.98,0.59,6.99,1.23,'ile',sig='*** | ***',note='K27M fold-change larger than propionyl')
arrow(670,Y-36,770,'ACAT1 → ACLY → HMGCS1',dash=True)
node(785,Y,'HMG-CoA cytosolic','M+2  via acetyl unit',2.06,0.60,0.08,0.15,1.36,1.93,'ile',sig='** | n.s.')
out.append(f'<text x="940" y="{Y-110}" class="keyfig">succinyl ÷ propionyl (per replicate)</text>')
out.append(f'<text x="940" y="{Y-92}" class="keyfig2">DIPGXIII  0.158 vs 0.069   FC 2.3  p=0.006</text>')
out.append(f'<text x="940" y="{Y-76}" class="keyfig2">BT245     0.262 vs 0.103   FC 2.5  p=0.001</text>')
out.append(f'<text x="940" y="{Y-60}" class="keyfig2">DMEM      0.149 vs 0.078   FC 1.9  p=0.106</text>')
out.append(f'<text x="940" y="{Y-40}" class="keyfig3">K27M raises both the size of the</text>')
out.append(f'<text x="940" y="{Y-26}" class="keyfig3">propionyl-CoA label AND the fraction</text>')
out.append(f'<text x="940" y="{Y-12}" class="keyfig3">carried on to succinyl-CoA.</text>')

# ---------------- VALINE ----------------
Y=430; band(300,196); lane(290,'Valine','— enters, never arrives','val')
nf(Y,120,900)
node(130,Y,'C4-acyl-CoA','M+4  isobutyryl',7.46,2.07,16.64,2.28,1.19,1.27,'val',sig='*** | n.s.',note='KO > K27M — entry is higher without K27M')
arrow(240,Y-36,330,'ACAD8 → HIBADH')
node(345,Y,'MMSA','not measured',None,None,None,None,None,None,'val')
out.append(f'<text x="353" y="{Y-32}" class="nd-txt">no channel</text>')
out.append(f'<rect x="345" y="{Y-58}" width="72" height="42" rx="5" class="ndbox"/>')
arrow(430,Y-36,520,'ALDH6A1',bad=True)
node(535,Y,'Propionyl-CoA','M+3',0.06,0.11,0.77,0.27,0.19,0.0,'val',nd=True,note='all values ≤ 1.07% noise ceiling')
arrow(655,Y-36,745,'PCC · MMUT',bad=True)
node(760,Y,'Succinyl-CoA','M+3',0.01,0.02,0.05,0.12,0.0,0.0,'val',nd=True,note='not detected')
out.append(f'<text x="900" y="{Y-104}" class="keyfig">Valine carbon is disposed of, not stored</text>')
out.append(f'<text x="900" y="{Y-86}" class="keyfig3">Replicated in both lines and both genotypes.</text>')
out.append(f'<text x="900" y="{Y-72}" class="keyfig3">In DIPGXIII KO, twice as much valine enters</text>')
out.append(f'<text x="900" y="{Y-58}" class="keyfig3">(16.6% vs 7.5%) and still nothing reaches</text>')
out.append(f'<text x="900" y="{Y-44}" class="keyfig3">propionyl-CoA — so the ALDH6A1 step is shut</text>')
out.append(f'<text x="900" y="{Y-30}" class="keyfig3">independently of H3K27M.</text>')

# ---------------- LEUCINE ----------------
Y=688; band(558,200); lane(548,'Leucine','— ketogenic exit, no mitochondrial HMG-CoA','leu')
nf(Y,120,900)
node(130,Y,'C5-acyl-CoA','M+5  isovaleryl',27.1,1.2,32.5,0.6,7.9,11.0,'leu',sig='*** | n.s.',note='no lab value exists — my correction')
arrow(240,Y-36,330,'IVD · MCC · AUH')
node(345,Y,'HMG-CoA mito','M+5',0.02,0.04,0.02,0.03,0.38,0.0,'leu',nd=True,note='not detected in either line — pool is cytosolic')
arrow(455,Y-36,545,'HMGCL')
node(560,Y,'3HB-CoA','M+3  via acetoacetate',1.88,0.88,0.21,0.25,0.96,0.47,'leu',sig='* | *',note='ketone recycling, K27M-enhanced')
arrow(670,Y-36,760,'ACLY → HMGCS1',dash=True)
node(775,Y,'HMG-CoA cytosolic','M+2  via acetyl unit',3.25,0.36,1.68,0.46,2.98,2.38,'leu',sig='*** | n.s.')
out.append(f'<text x="900" y="{Y-104}" class="keyfig">Leucine feeds the sterol precursor pool</text>')
out.append(f'<text x="900" y="{Y-86}" class="keyfig3">Mitochondrial HMG-CoA (M+5) is absent, so the</text>')
out.append(f'<text x="900" y="{Y-72}" class="keyfig3">measured 3HMG-CoA is cytosolic. Its M+2 and the</text>')
out.append(f'<text x="900" y="{Y-58}" class="keyfig3">3HB-CoA M+3 are both K27M-enhanced in DIPGXIII.</text>')

svg=f'''<svg viewBox="0 0 1180 772" width="1180" height="772" role="img" aria-label="Quantitative three-branch BCAA carbon map with K27M versus KO enrichment at each node">
<defs>
<marker id="ah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" class="ahead"/></marker>
<marker id="ahb" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" class="aheadb"/></marker>
</defs>
{''.join(out)}
</svg>'''
open('svg2.txt','w').write(svg); print(len(svg))
