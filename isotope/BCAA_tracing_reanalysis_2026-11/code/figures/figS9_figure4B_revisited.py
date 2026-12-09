import json, math
D=json.load(open('/tmp/claude-0/-home-claude/382ff8bb-5525-59d4-8fe7-f7f58739e6ab/scratchpad/snyder/fig4b_bars.json'))
out=[]
def esc(s): return str(s).replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')
ORDER=['Acetyl-CoA','3HMG-CoA','Succinyl-CoA','Butyryl-CoA','CoASH','Glutaryl-CoA','Malonyl-CoA','Propionyl-CoA','3HB-CoA']
PW=127; BH=74; BW=20; GAP=11; X0=66
def rec(line,met): return next(r for r in D if r['line']==line and r['met']==met)
def panel(x,yb,r):
    K,Ks,O,Os=r['nrmK'],r['nrmKsem'],r['nrmO'],r['nrmOsem']
    pK,pO=r['nrmKpts'],r['nrmOpts']; p=r['nrm_p']
    top=max(max(pK),max(pO),K+Ks,O+Os)*1.20; S=BH/top
    out.append(f'<line x1="{x-5}" y1="{yb}" x2="{x+BW*2+GAP+8}" y2="{yb}" class="axis"/>')
    out.append(f'<line x1="{x-5}" y1="{yb-BH-8}" x2="{x-5}" y2="{yb}" class="axis"/>')
    out.append(f'<text x="{x-8}" y="{yb-BH-2}" class="ytick">{top:.1f}</text>')
    out.append(f'<text x="{x-8}" y="{yb+3}" class="ytick">0</text>')
    for dx,m,sem,pts,kind in [(0,K,Ks,pK,'k'),(BW+GAP,O,Os,pO,'o')]:
        bx=x+dx; h=m*S; e=sem*S
        out.append(f'<rect x="{bx}" y="{yb-h}" width="{BW}" height="{h}" class="bar {kind}"/>')
        out.append(f'<line x1="{bx+BW/2}" y1="{yb-h-e}" x2="{bx+BW/2}" y2="{yb-h+min(e,h)}" class="ebar"/>')
        out.append(f'<line x1="{bx+BW/2-3.5}" y1="{yb-h-e}" x2="{bx+BW/2+3.5}" y2="{yb-h-e}" class="ebar"/>')
        for i,v in enumerate(pts):
            out.append(f'<circle cx="{bx+BW/2+(i-2)*3.7:.1f}" cy="{yb-v*S:.1f}" r="2.1" class="dot {kind}"/>')
        out.append(f'<text x="{bx+BW/2}" y="{yb+12}" class="xlab">{"K27M" if kind=="k" else "KO"}</text>')
    fc=r['nrm_log2FC']
    cls='fc up' if (p<0.05 and fc>0) else ('fc dn' if (p<0.05 and fc<0) else 'fc ns')
    out.append(f'<text x="{x+(BW*2+GAP)/2}" y="{yb+25}" class="{cls}">{fc:+.2f}</text>')
    ps=f'{p:.4f}' if p>=0.0001 else f'{p:.0e}'
    out.append(f'<text x="{x+(BW*2+GAP)/2}" y="{yb+35}" class="pv">p = {ps}</text>')
def title(x,y,met):
    out.append(f'<text x="{x+(BW*2+GAP)/2}" y="{y}" class="mt">{esc(met.replace("-CoA",""))}</text>')

out.append('<rect x="0" y="34" width="1180" height="170" rx="4" class="band"/>')
out.append('<text x="16" y="24" class="sec">BT245<tspan class="secsub" dx="10">normalised abundance, % of total CoA pool · [U-¹³C]leucine arm, batch 240911, n = 5</tspan></text>')
for i,m in enumerate(ORDER):
    x=X0+i*PW; title(x,54,m); panel(x,158,rec('BT245',m))
out.append('<rect x="0" y="248" width="1180" height="170" rx="4" class="band"/>')
out.append('<text x="16" y="238" class="sec">DIPGXIII<tspan class="secsub" dx="10">same quantity, same batch and tracer arm</tspan></text>')
for i,m in enumerate(ORDER):
    x=X0+i*PW; title(x,268,m); panel(x,372,rec('DIPGXIII',m))

# ---- dumbbell comparison
Y=470
out.append('<rect x="0" y="448" width="1180" height="268" rx="4" class="band"/>')
out.append('<text x="16" y="438" class="sec">What changes against Figure 4B<tspan class="secsub" dx="10">published log2FC (= raw, reproduced exactly) → the same contrast after dividing by total CoA</tspan></text>')
LX=-2.6; RX=2.6
for ci,(line,cx0) in enumerate([('BT245',130),('DIPGXIII',680)]):
    W=380
    def sx(v): return cx0+(v-LX)/(RX-LX)*W
    out.append(f'<text x="{cx0+W/2}" y="{Y-8}" class="dbtitle">{line}</text>')
    out.append(f'<line x1="{sx(0)}" y1="{Y}" x2="{sx(0)}" y2="{Y+9*22+6}" class="zero"/>')
    for t in [-2,-1,0,1,2]:
        out.append(f'<text x="{sx(t)}" y="{Y+9*22+20}" class="dbtick">{t:+d}</text>' if t else f'<text x="{sx(t)}" y="{Y+9*22+20}" class="dbtick">0</text>')
    order2=sorted(ORDER,key=lambda m:-rec(line,m)['raw_log2FC'])
    for j,m in enumerate(order2):
        r=rec(line,m); yy=Y+14+j*22
        a,b=r['raw_log2FC'],r['nrm_log2FC']
        out.append(f'<text x="{cx0-8}" y="{yy+3}" class="dblab">{esc(m.replace("-CoA",""))}</text>')
        out.append(f'<line x1="{sx(a)}" y1="{yy}" x2="{sx(b)}" y2="{yy}" class="dbline"/>')
        out.append(f'<circle cx="{sx(a)}" cy="{yy}" r="4" class="dbraw"/>')
        sig = r['nrm_p']<0.05
        out.append(f'<circle cx="{sx(b)}" cy="{yy}" r="4.6" class="dbnrm{" sig" if sig else ""}"/>')
    out.append(f'<text x="{cx0+W/2}" y="{Y+9*22+34}" class="dbaxis">log₂ fold change (K27M / KO)</text>')
out.append(f'<circle cx="150" cy="{Y+9*22+52}" r="4" class="dbraw"/><text x="160" y="{Y+9*22+56}" class="lg">Figure 4B as published (raw)</text>')
out.append(f'<circle cx="370" cy="{Y+9*22+52}" r="4.6" class="dbnrm sig"/><text x="381" y="{Y+9*22+56}" class="lg">normalised, p &lt; 0.05</text>')
out.append(f'<circle cx="560" cy="{Y+9*22+52}" r="4.6" class="dbnrm"/><text x="571" y="{Y+9*22+56}" class="lg">normalised, n.s.</text>')

svg=f'''<svg viewBox="0 0 1180 740" width="1180" height="740" role="img" aria-label="Normalised acyl-CoA abundance K27M versus KO in BT245 and DIPGXIII leucine arm, and comparison with published Figure 4B log2 fold changes">
{''.join(out)}
</svg>'''
open('svg9.txt','w').write(svg); print(len(svg))
