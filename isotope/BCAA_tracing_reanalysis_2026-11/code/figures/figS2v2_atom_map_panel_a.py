# Panel a: atom-resolved carbon fate of the three BCAAs.
# Layout after Green et al. Nat Chem Biol 2016;12:15-21 Fig 2a (PMID 26571352),
# extended to the BCAT1 step and carried through to succinyl-CoA / the acetyl units.
out=[]
def esc(s): return str(s).replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')
DX=21.0; DY=17.0; R=7.2
LAST=[0.0]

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
    LAST[0]=yt+(12 if sub else 0)
    return LAST[0]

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

Y1,Y2,Y3,Y4,Y5=106,228,350,472,594
out.append('<rect x="0" y="50" width="1180" height="630" rx="4" class="band"/>')
out.append('<text x="16" y="30" class="palab">a</text>')
out.append('<text x="38" y="30" class="sec">Where each BCAA carbon ends up<tspan class="secsub" dx="10">● carbon from the [U-¹³C] tracer · ○ carbon from CO₂ (unlabelled) · ● carbon lost as CO₂</tspan></text>')
out.append('<text x="38" y="45" class="credit">Layout after Green et al., Nat Chem Biol 2016;12:15–21, Fig 2a; extended here to the BCAT1 step and onward to succinyl-CoA.</text>')
CX=[212,590,968]
for cx in CX[1:]:
    out.append(f'<line x1="{cx-189}" y1="62" x2="{cx-189}" y2="672" class="coldiv"/>')

# ---------------- VALINE ----------------
cx=CX[0]
out.append(f'<text x="{cx}" y="76" class="aatitle t-val">L-Valine<tspan class="aasub" dx="8">5 C</tspan></text>')
mol(cx,Y1,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(3,-0.85,'f'),(3,0.85,'f')],[(0,1),(1,2),(2,3),(2,4)],'val',
    'HOOC–CH(NH₂)–CH(CH₃)₂','C1 carboxyl · C2 α-amino',nums=['1','2','3','4','5'])
step(cx,Y2,'BCAT1','then BCKDH',co2out='= C1')
mol(cx,Y2,[(0,0,'f'),(1,0,'f'),(2,-0.85,'f'),(2,0.85,'f')],[(0,1),(1,2),(1,3)],'val',
    'Isobutyryl-CoA','M+4 — C2 C3 C4 C5',nums=['2','3','4','5'],coa=True)
step(cx,Y3,'ACAD8 · ECHS1','HIBCH · HIBADH')
mol(cx,Y3,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(1,0.85,'f')],[(0,1),(1,2),(1,3)],'val',
    'Methylmalonate semialdehyde','C4 aldehyde · C2 carboxyl',nums=['4','3','2','5'])
step(cx,Y4,'ALDH6A1',co2out='= C2')
mol(cx,Y4,[(0,0,'f'),(1,0,'f'),(2,0,'f')],[(0,1),(1,2)],'val',
    'Propionyl-CoA','M+3 — C4 C3 C5',nums=['4','3','5'],coa=True)
step(cx,Y5,'PCC · MCEE · MMUT',co2in_=True)
mol(cx,Y5,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(3,0,'o')],[(0,1),(1,2),(2,3)],'val',
    'Succinyl-CoA','M+3 — free carboxyl is the fixed CO₂',coa=True)

# ---------------- ISOLEUCINE ----------------
cx=CX[1]
out.append(f'<text x="{cx}" y="76" class="aatitle t-ile">L-Isoleucine<tspan class="aasub" dx="8">6 C</tspan></text>')
mol(cx,Y1,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(3,0,'f'),(4,0,'f'),(2,0.95,'f')],[(0,1),(1,2),(2,3),(3,4),(2,5)],'ile',
    'HOOC–CH(NH₂)–CH(CH₃)–CH₂–CH₃','C1 carboxyl · C6 methyl branch',nums=['1','2','3','4','5','6'])
step(cx,Y2,'BCAT1','then BCKDH',co2out='= C1')
mol(cx,Y2,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(3,0,'f'),(1,0.95,'f')],[(0,1),(1,2),(2,3),(1,4)],'ile',
    '2-Methylbutyryl-CoA','M+5 — C2 C3 C4 C5 C6',nums=['2','3','4','5','6'],coa=True)
step(cx,Y3,'ACADSB · ECHS1','MHBD')
mol(cx,Y3,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(3,0,'f'),(1,0.95,'f')],[(0,1),(1,2),(2,3),(1,4)],'ile',
    '2-Methylacetoacetyl-CoA','cleaved between C3 and C4',nums=['2','3','4','5','6'],coa=True)
out.append(f'<line x1="{cx-7}" y1="{Y3-20}" x2="{cx+7}" y2="{Y3+24}" class="scissor"/>')
step(cx,Y4,'ACAT1','thiolysis')
b=mol(cx-78,Y4,[(0,0,'f'),(1,0,'f'),(2,0,'f')],[(0,1),(1,2)],'ile','Propionyl-CoA','M+3 — C2 C3 C6',nums=['2','3','6'],coa=True)
mol(cx+86,Y4,[(0,0,'f'),(1,0,'f')],[(0,1)],'ile','Acetyl-CoA','M+2 — C4 C5',nums=['4','5'],coa=True)
step(cx-78,Y5,'PCC · MMUT',co2in_=True,side=-1,bot=b)
mol(cx-78,Y5,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(3,0,'o')],[(0,1),(1,2),(2,3)],'ile',
    'Succinyl-CoA','M+3 — free carboxyl is the fixed CO₂',coa=True)
for k,t in enumerate(['Isoleucine is the only branch','that yields both a 3-carbon','and a 2-carbon unit.']):
    out.append(f'<text x="{cx+96}" y="{Y5-6+k*15}" class="pnote">{t}</text>')

# ---------------- LEUCINE ----------------
cx=CX[2]
out.append(f'<text x="{cx}" y="76" class="aatitle t-leu">L-Leucine<tspan class="aasub" dx="8">6 C</tspan></text>')
mol(cx,Y1,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(3,0,'f'),(4,-0.85,'f'),(4,0.85,'f')],[(0,1),(1,2),(2,3),(3,4),(3,5)],'leu',
    'HOOC–CH(NH₂)–CH₂–CH(CH₃)₂','C1 carboxyl · C2 α-amino',nums=['1','2','3','4','5','6'])
step(cx,Y2,'BCAT1','then BCKDH',co2out='= C1')
mol(cx,Y2,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(3,-0.85,'f'),(3,0.85,'f')],[(0,1),(1,2),(2,3),(2,4)],'leu',
    'Isovaleryl-CoA','M+5 — C2 C3 C4 C5 C6',nums=['2','3','4','5','6'],coa=True)
step(cx,Y3,'IVD · MCC','AUH',co2in_=True,side=-1)
mol(cx,Y3,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(3,0,'f'),(4,0,'o'),(2,0.95,'f')],[(0,1),(1,2),(2,3),(3,4),(2,5)],'leu',
    'HMG-CoA','M+5 of 6 — C5 carboxyl is the fixed CO₂',nums=['2','3','4','6','','5'],coa=True)
out.append(f'<line x1="{cx-17}" y1="{Y3-20}" x2="{cx-3}" y2="{Y3+24}" class="scissor"/>')
step(cx,Y4,'HMGCL')
mol(cx-92,Y4,[(0,0,'f'),(1,0,'f')],[(0,1)],'leu','Acetyl-CoA','M+2 — C2 C3',nums=['2','3'],coa=True)
b=mol(cx+74,Y4,[(0,0,'f'),(1,0,'f'),(2,0,'f'),(3,0,'o')],[(0,1),(1,2),(2,3)],'leu','Acetoacetate','M+3 of 4',nums=['5','4','6',''])
step(cx+74,Y5,'thiolysis',bot=b)
mol(cx+30,Y5,[(0,0,'f'),(1,0,'f')],[(0,1)],'leu','Acetyl-CoA','M+2',nums=['5','4'],coa=True)
mol(cx+134,Y5,[(0,0,'f'),(1,0,'o')],[(0,1)],'leu','Acetyl-CoA','M+1',nums=['6',''],coa=True)
for k,t in enumerate(['Leucine gives three acetyl','units — M+2, M+2 and M+1.','The M+1 carries the fixed','CO₂ carbon.']):
    out.append(f'<text x="{cx-92}" y="{Y5-6+k*15}" class="pnote">{t}</text>')
open('svga.txt','w').write('\n'.join(out))
print('panel a ok')
