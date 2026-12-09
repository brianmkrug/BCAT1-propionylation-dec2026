import math
out=[]
def esc(s): return str(s).replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')
def arc(cx,cy,r0,r1,a0,a1):
    def pt(r,a):
        a=math.radians(a-90); return cx+r*math.cos(a), cy+r*math.sin(a)
    large=1 if (a1-a0)>180 else 0
    x0,y0=pt(r1,a0); x1,y1=pt(r1,a1); x2,y2=pt(r0,a1); x3,y3=pt(r0,a0)
    return (f'M {x0:.2f} {y0:.2f} A {r1} {r1} 0 {large} 1 {x1:.2f} {y1:.2f} '
            f'L {x2:.2f} {y2:.2f} A {r0} {r0} 0 {large} 0 {x3:.2f} {y3:.2f} Z')
def donut(cx,cy,r0,r1,data,title,sub,hero='Propionyl-CoA',labels=True,target=142):
    out.append(f'<text x="{cx}" y="{cy-r1-26}" class="dtitle">{esc(title)}</text>')
    out.append(f'<text x="{cx}" y="{cy-r1-12}" class="dsub">{esc(sub)}</text>')
    cum=0.0
    for name,v in data:
        if name==hero: break
        cum+=v
    start=target-(cum*3.6+dict(data)[hero]*1.8)
    a=start
    for i,(name,v) in enumerate(data):
        a1=a+v*3.6
        cls='sl-hero' if name==hero else f'sl{i%5}'
        out.append(f'<path d="{arc(cx,cy,r0,r1,a,a1)}" class="{cls}"/>')
        a=a1
    hv=dict(data)[hero]
    out.append(f'<text x="{cx}" y="{cy-4}" class="dcen">{hv:.1f}%</text>')
    out.append(f'<text x="{cx}" y="{cy+11}" class="dcenlab">propionyl-CoA</text>')
    if labels:
        a=start
        for name,v in data:
            mid=a+v*1.8; a+=v*3.6
            if v<3.0: continue
            ang=math.radians(mid-90); lr=r1+13
            x=cx+lr*math.cos(ang); y=cy+lr*math.sin(ang)
            anc='start' if math.cos(ang)>0.1 else ('end' if math.cos(ang)<-0.1 else 'middle')
            cls='dlab hero' if name==hero else 'dlab'
            out.append(f'<text x="{x:.1f}" y="{y:.1f}" class="{cls}" text-anchor="{anc}">{esc(name.replace("-CoA",""))} {v:.1f}%</text>')
    # hero leader
    a=start
    for name,v in data:
        if name==hero:
            mid=a+v*1.8
            ang=math.radians(mid-90)
            x0=cx+(r1+3)*math.cos(ang); y0=cy+(r1+3)*math.sin(ang)
            x1=cx+(r1+30)*math.cos(ang); y1=cy+(r1+30)*math.sin(ang)
            out.append(f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" y2="{y1:.1f}" class="lead"/>')
            anc='start' if math.cos(ang)>0 else 'end'
            dx=4 if math.cos(ang)>0 else -4
            out.append(f'<text x="{x1+dx:.1f}" y="{y1+3:.1f}" class="dlab hero" text-anchor="{anc}">Propionyl {v:.1f}%</text>')
            break
        a+=v*3.6

NT=[('Acetyl-CoA',59.02),('3HMG-CoA',26.82),('Butyryl-CoA',5.48),('Succinyl-CoA',2.95),('Malonyl-CoA',1.97),('Propionyl-CoA',1.92),('Glutaryl-CoA',1.36),('3HB-CoA',0.48)]
KD=[('Acetyl-CoA',58.51),('3HMG-CoA',22.49),('Butyryl-CoA',6.71),('Succinyl-CoA',4.43),('Glutaryl-CoA',3.78),('Malonyl-CoA',2.76),('Propionyl-CoA',1.11),('3HB-CoA',0.21)]
donut(250,190,62,112,NT,'shNT','DIPGXIII K27M, n = 15')
donut(640,190,62,112,KD,'shBCAT1','DIPGXIII K27M, n = 15')
out.append(f'<text x="880" y="110" class="keyfig">Propionyl-CoA share</text>')
out.append(f'<text x="880" y="130" class="keyfig2">shNT      1.92% ± 0.79</text>')
out.append(f'<text x="880" y="146" class="keyfig2">shBCAT1   1.11% ± 0.39</text>')
out.append(f'<text x="880" y="162" class="keyfig2">1.73×   p = 0.0018</text>')
out.append(f'<text x="880" y="186" class="keyfig3">Composition cancels loading, so this</text>')
out.append(f'<text x="880" y="200" class="keyfig3">comparison is unaffected by the lower</text>')
out.append(f'<text x="880" y="214" class="keyfig3">shBCAT1 cell harvest.</text>')
out.append(f'<text x="880" y="238" class="keyfig3">Propionyl-CoA is among the smallest</text>')
out.append(f'<text x="880" y="252" class="keyfig3">pools measured — under 2% of signal,</text>')
out.append(f'<text x="880" y="266" class="keyfig3">about 1/30th of acetyl-CoA.</text>')

svg=f'''<svg viewBox="0 0 1180 330" width="1180" height="330" role="img" aria-label="Donut charts of acyl-CoA signal composition in shNT and shBCAT1 DIPGXIII cells">
{''.join(out)}
</svg>'''
open('svg5.txt','w').write(svg); print(len(svg))
