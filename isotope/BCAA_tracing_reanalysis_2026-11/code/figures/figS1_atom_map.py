R=9.5; SP=22
out=[]
def esc(s): return s.replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')
def mol(x,y,name,atoms,tr,sub=None,badge=None,kind='obs'):
    out.append(f'<text x="{x}" y="{y-17}" class="mname">{esc(name)}</text>')
    if sub: out.append(f'<text x="{x}" y="{y-5}" class="msub">{esc(sub)}</text>')
    for i,(lab,on) in enumerate(atoms):
        cx=x+R+i*SP; cy=y+R+5
        if on: out.append(f'<circle cx="{cx}" cy="{cy}" r="{R}" class="c-{tr}"/><text x="{cx}" y="{cy+3.5}" class="alab on">{esc(lab)}</text>')
        else: out.append(f'<circle cx="{cx}" cy="{cy}" r="{R}" class="c-off"/><text x="{cx}" y="{cy+3.5}" class="alab">{esc(lab)}</text>')
    if badge:
        cls={'obs':f'b-{tr}','miss':'b-miss','exp':'b-exp'}[kind]
        out.append(f'<text x="{x}" y="{y+R*2+20}" class="badge {cls}">{esc(badge)}</text>')
def arrow(x1,y1,x2,y2,label=None,lx=None,ly=None,dash=False,anchor='middle'):
    d=' stroke-dasharray="4 3"' if dash else ''
    out.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" class="arr"{d} marker-end="url(#ah)"/>')
    if label:
        lx=lx if lx is not None else (x1+x2)/2; ly=ly if ly is not None else min(y1,y2)-7
        out.append(f'<text x="{lx}" y="{ly}" class="enz" text-anchor="{anchor}">{esc(label)}</text>')
def co2(x,y,lab,tr):
    out.append(f'<circle cx="{x}" cy="{y}" r="{R}" class="c-{tr}"/><text x="{x}" y="{y+3.5}" class="alab on">{esc(lab)}</text><text x="{x+14}" y="{y+4}" class="co2">CO₂</text>')
def lane(y,label,sub):
    out.append(f'<text x="16" y="{y}" class="lane">{esc(label)}<tspan class="lanesub" dx="10">{esc(sub)}</tspan></text>')
def note(x,y,txt,cls='note'):
    for i,l in enumerate(txt.split('\n')):
        out.append(f'<text x="{x}" y="{y+i*14}" class="{cls}">{esc(l)}</text>')
def band(y,h):
    out.append(f'<rect x="0" y="{y}" width="1240" height="{h}" rx="4" class="band"/>')
L=lambda labs: [(l,True) for l in labs]
X=lambda labs: [(l,False) for l in labs]

# ============ ISOLEUCINE ============
Y=86
band(36,236)
lane(26,'[U-¹³C₆] Isoleucine','— runs to completion')
mol(16,Y+22,'L-Ile',L(['1','2','3','4','5','6']),'ile',sub='C6 = methyl on C3')
co2(200,Y+66,'1','ile')
arrow(156,Y+37,236,Y+37,'BCAT1/2 → BCKDH',196,Y+24)
mol(244,Y+22,'2-Methylbutyryl-CoA',L(['2','3','6','4','5']),'ile',badge='M+5  33.2%   (C5 channel)')
arrow(360,Y+37,440,Y+37,'SBCAD · ECHS1 · HSD17B10',400,Y+24)
mol(448,Y+22,'2-Methylacetoacetyl-CoA',L(['2','3','6','4','5']),'ile')
arrow(566,Y+30,660,Y-2,'ACAT1',613,Y-2)
arrow(566,Y+44,660,Y+112)
mol(668,Y-12,'Propionyl-CoA',L(['2','3','6']),'ile',badge='M+3  21.6%')
mol(668,Y+102,'Acetyl-CoA',L(['4','5']),'ile',badge='M+2  0.8%  (pool diluted)',kind='exp')
arrow(740,Y+3,884,Y+3,'PCC + unlabeled CO₂ · MMUT',812,Y-10)
mol(892,Y-12,'Succinyl-CoA',L(['2','3','6'])+X(['c']),'ile',badge='M+3  3.5%  → TCA')
note(892,Y+54,'succinyl/propionyl M+3 ratio 0.16:\nmost labelled propionyl-CoA does NOT\ngo on to anaplerosis in 24 h')
note(612,Y+150,'The paired acetyl unit is real but swamped by glucose/glutamine carbon.\nIt is detectable downstream: cytosolic HMG-CoA M+2 = 2.5% ≈ 3 × acetyl-CoA M+2,\nthe exact combinatorial expectation for an HMG built from three acetyl units.')

# ============ VALINE ============
Y=372
band(322,250)
lane(312,'[U-¹³C₅] Valine','— stalls one step short of propionyl-CoA')
mol(16,Y+22,'L-Val',L(['1','2','3','4','4′']),'val',sub='C4/C4′ = gem-dimethyl')
co2(182,Y+66,'1','val')
arrow(138,Y+37,218,Y+37,'BCAT1/2 → BCKDH',178,Y+24)
mol(226,Y+22,'Isobutyryl-CoA',L(['2','3','4','4′']),'val',badge='M+4  6.2%   (C4 channel)')
arrow(320,Y+37,396,Y+37,'ACAD8 · ECHS1',358,Y+24)
mol(404,Y+22,'3-HIB-CoA',L(['2','3','4','4′']),'val')
arrow(498,Y+37,574,Y+37,'HIBCH',536,Y+24)
mol(582,Y+22,'3-Hydroxyisobutyrate',L(['2','3','4','4′']),'val',sub='free acid — exportable')
arrow(626,Y+62,626,Y+108,dash=True)
note(636,Y+94,'efflux (Jang 2016)')
arrow(676,Y+37,752,Y+37,'HIBADH',714,Y+24)
mol(760,Y+22,'MMSA',L(['2','3','4','4′']),'val',sub='methylmalonate semialdehyde')
arrow(856,Y+37,968,Y+37,'ALDH6A1',912,Y+8)
out.append(f'<rect x="888" y="{Y+22}" width="48" height="30" rx="5" class="block"/>')
co2(880,Y+92,'2','val')
mol(976,Y+22,'Propionyl-CoA',L(['4′','3','4']),'val',badge='M+3 expected · 0.6% obs',kind='miss')
note(976,Y+86,'Succinyl-CoA M+3: 0.3%\nValeryl (C5) channel: 1.8%\n— valine has no C5-CoA')
note(226,Y+118,'Valine carbon reaches MMSA and stops. The ALDH6A1 step — the only route from valine to propionyl-CoA —\ncarries essentially no flux in these lines. Independent support: ALDH6A1 is the most depleted BCAA gene in\nK27M progenitors (−0.64) while upstream HIBADH tracks BCAT1 (ρ 0.72) — see the cross-cohort scRNA analysis.',cls='note strong')

# ============ LEUCINE ============
Y=672
band(622,250)
lane(612,'[U-¹³C₆,¹⁵N] Leucine','— diverted to ketogenic / lipogenic acetyl units')
mol(16,Y+22,'L-Leu',L(['1','2','3','4','5','6']),'leu',sub='C5/C6 = gem-dimethyl')
co2(200,Y+66,'1','leu')
arrow(156,Y+37,236,Y+37,'BCAT1/2 → BCKDH',196,Y+24)
mol(244,Y+22,'Isovaleryl-CoA',L(['2','3','4','6','5']),'leu',badge='M+5  24.1%   (C5 channel)')
arrow(360,Y+37,440,Y+37,'IVD · MCC +CO₂ · AUH',400,Y+24)
mol(448,Y+22,'HMG-CoA, mitochondrial',L(['2','3','4','6','5'])+X(['c']),'leu',badge='M+5 expected · 0.2%',kind='miss')
arrow(590,Y+28,672,Y-2,'HMGCL',631,Y-4)
arrow(604,Y+52,700,Y+112)
mol(680,Y-12,'Acetyl-CoA',L(['2','3']),'leu',badge='M+2  1.4%')
mol(680,Y+102,'Acetoacetate',L(['4','6','5'])+X(['c']),'leu',sub='M+3')
arrow(786,Y+117,862,Y+117,'OXCT1 / AACS',824,Y+104)
mol(870,Y+102,'3-Hydroxybutyryl-CoA',X(['c'])+L(['5','6','4']),'leu',badge='M+3  6.3%')
arrow(760,Y+3,962,Y+3,'cytosol: ACLY → HMGCS1 (3 acetyl units)',861,Y-10)
mol(970,Y-12,'HMG-CoA, cytosolic',L(['2','3'])+X(['·','·','·','·']),'leu',badge='M+2  5.0%  = 3.5 × acetyl M+2')
note(620,Y+168,'No M+5 anywhere in the measured HMG-CoA pool, so what the assay sees is cytosolic sterol-precursor\nHMG-CoA, not the leucine-degradation intermediate. Leucine carbon arrives there as acetyl units.')

svg=f'''<svg viewBox="0 0 1240 952" width="1240" height="952" role="img" aria-label="Atom-resolved map of isoleucine, valine and leucine carbon into short-chain acyl-CoAs in H3K27M glioma lines">
<defs><marker id="ah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" class="ahead"/></marker></defs>
{''.join(out)}
</svg>'''
open('svg.txt','w').write(svg)
print(len(svg))
