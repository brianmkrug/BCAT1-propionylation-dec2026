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
def donut(cx,cy,r0,r1,data,title,sub,hero='Propionyl-CoA',target=142):
    out.append(f'<text x="{cx}" y="{cy-r1-26}" class="dtitle">{esc(title)}</text>')
    out.append(f'<text x="{cx}" y="{cy-r1-12}" class="dsub">{esc(sub)}</text>')
    cum=0.0
    for n,v in data:
        if n==hero: break
        cum+=v
    start=target-(cum*3.6+dict(data)[hero]*1.8); a=start
    for i,(name,v) in enumerate(data):
        a1=a+v*3.6
        cls='sl-hero' if name==hero else ('sl-coash' if name=='CoASH' else f'sl{i%5}')
        out.append(f'<path d="{arc(cx,cy,r0,r1,a,a1)}" class="{cls}"/>')
        a=a1
    hv=dict(data)[hero]
    out.append(f'<text x="{cx}" y="{cy-4}" class="dcen">{hv:.2f}%</text>')
    out.append(f'<text x="{cx}" y="{cy+11}" class="dcenlab">propionyl-CoA</text>')
    a=start
    for name,v in data:
        mid=a+v*1.8; a+=v*3.6
        if v<3.2 or name==hero: continue
        ang=math.radians(mid-90); lr=r1+13
        x=cx+lr*math.cos(ang); y=cy+lr*math.sin(ang)
        anc='start' if math.cos(ang)>0.1 else ('end' if math.cos(ang)<-0.1 else 'middle')
        cls='dlab coash' if name=='CoASH' else 'dlab'
        out.append(f'<text x="{x:.1f}" y="{y:.1f}" class="{cls}" text-anchor="{anc}">{esc(name.replace("-CoA",""))} {v:.1f}%</text>')
    a=start
    for name,v in data:
        if name==hero:
            ang=math.radians(a+v*1.8-90)
            x0=cx+(r1+3)*math.cos(ang); y0=cy+(r1+3)*math.sin(ang)
            x1=cx+(r1+32)*math.cos(ang); y1=cy+(r1+32)*math.sin(ang)
            out.append(f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" y2="{y1:.1f}" class="lead"/>')
            anc='start' if math.cos(ang)>0 else 'end'; dx=4 if math.cos(ang)>0 else -4
            out.append(f'<text x="{x1+dx:.1f}" y="{y1+3:.1f}" class="dlab hero" text-anchor="{anc}">Propionyl {v:.2f}%</text>')
            break
        a+=v*3.6

K=[('Acetyl-CoA',40.29),('3HMG-CoA',28.72),('Glutaryl-CoA',11.14),('Butyryl-CoA',9.49),('Succinyl-CoA',3.79),('CoASH',3.50),('Malonyl-CoA',2.29),('Propionyl-CoA',0.58),('3HB-CoA',0.20)]
O=[('Acetyl-CoA',40.39),('Butyryl-CoA',23.23),('3HMG-CoA',18.41),('Succinyl-CoA',6.33),('Glutaryl-CoA',6.21),('CoASH',3.27),('Malonyl-CoA',0.99),('Propionyl-CoA',0.78),('3HB-CoA',0.40)]
donut(250,190,62,112,K,'K27M-HPLM','n = 5')
donut(640,190,62,112,O,'KO-HPLM','n = 5')
out.append('<text x="870" y="92" class="keyfig">Propionyl-CoA, % of total CoA</text>')
out.append('<text x="870" y="112" class="keyfig2">K27M   0.580% ± 0.113</text>')
out.append('<text x="870" y="128" class="keyfig2">KO     0.776% ± 0.063</text>')
out.append('<text x="870" y="144" class="keyfig2">KO is 1.34× higher   p = 0.014</text>')
out.append('<text x="870" y="168" class="keyfig3">Raw peak area says the opposite —</text>')
out.append('<text x="870" y="182" class="keyfig3">K27M 1.98× higher, p = 0.004 — but</text>')
out.append('<text x="870" y="196" class="keyfig3">KO samples carry 2.7× less total CoA,</text>')
out.append('<text x="870" y="210" class="keyfig3">and that difference is the whole effect.</text>')
out.append('<text x="870" y="234" class="keyfig">The denominator checks out</text>')
out.append('<text x="870" y="252" class="keyfig3">Free CoASH is 3.50% of total CoA in</text>')
out.append('<text x="870" y="266" class="keyfig3">K27M and 3.27% in KO (p = 0.28), so</text>')
out.append('<text x="870" y="280" class="keyfig3">pool acylation does not differ and the</text>')
out.append('<text x="870" y="294" class="keyfig3">normalisation is not circular.</text>')

svg=f'''<svg viewBox="0 0 1180 345" width="1180" height="345" role="img" aria-label="CoA pool composition donuts for K27M-HPLM and KO-HPLM with propionyl-CoA highlighted">
{''.join(out)}
</svg>'''
open('svg7.txt','w').write(svg); print(len(svg))
