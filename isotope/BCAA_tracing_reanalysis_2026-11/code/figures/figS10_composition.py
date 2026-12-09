import json
B='/tmp/claude-0/-home-claude/382ff8bb-5525-59d4-8fe7-f7f58739e6ab/scratchpad/snyder/'
L=json.load(open(B+'figS10.json')); D=json.load(open(B+'shbcat1_bars.json'))
out=[]
def esc(s): return str(s).replace('&','&amp;').replace('<','&lt;').replace('>','&gt;')
def ps(p): return f'{p:.3f}' if p>=0.001 else (f'{p:.1e}'.replace('e-0','e−').replace('e-','e−'))
def rec(sc,m): return next(r for r in D if r['scope']==sc and r['met']==m)
ORDER=['Acetyl-CoA','3HMG-CoA','Butyryl-CoA','CoASH','Succinyl-CoA','Glutaryl-CoA','Malonyl-CoA','Propionyl-CoA','3HB-CoA']
SC=['pooled','Iso','Val','Leu']; SCL={'pooled':'all 15','Iso':'Ile','Val':'Val','Leu':'Leu'}

# ---------- BAND 1: loading + denominator ----------
out.append('<rect x="0" y="34" width="1180" height="176" rx="4" class="band"/>')
out.append('<text x="16" y="24" class="sec">Why the denominator matters here<tspan class="secsub" dx="10">DIPGXIII K27M shNT vs shBCAT1 · batch 240911 · n = 5 per tracer arm, 15 pooled</tspan></text>')
def loadpanel(x0,yb,BH,key,ttl,sub,fmt,unit):
    sub=sub+('  ·  '+unit if unit else '')
    vals=[]
    for r in L['load']:
        if key=='t': vals+= r['tNTpts']+r['tKDpts']
        else: vals+= r['cNTpts']+r['cKDpts']
    top=max(vals)*1.18; S=BH/top
    out.append(f'<text x="{x0-6}" y="{yb-BH-20}" class="ctxl">{ttl}</text>')
    out.append(f'<text x="{x0-6}" y="{yb-BH-8}" class="ctxl2">{sub}</text>')
    out.append(f'<line x1="{x0-8}" y1="{yb}" x2="{x0+3*98+46}" y2="{yb}" class="axis"/>')
    out.append(f'<line x1="{x0-8}" y1="{yb-BH-4}" x2="{x0-8}" y2="{yb}" class="axis"/>')
    out.append(f'<text x="{x0-11}" y="{yb-BH+2}" class="ytick">{top:{fmt}}</text>')
    out.append(f'<text x="{x0-11}" y="{yb+3}" class="ytick">0</text>')
    for i,r in enumerate(L['load']):
        bx=x0+i*98
        if key=='t': a,b,sa,sb,pp=r['tNT'],r['tKD'],r['tNTsem'],r['tKDsem'],r['tp']; pa,pb=r['tNTpts'],r['tKDpts']; rr=r['tratio']
        else: a,b,sa,sb,pp=r['cNT'],r['cKD'],r['cNTsem'],r['cKDsem'],r['cp']; pa,pb=r['cNTpts'],r['cKDpts']; rr=r['cratio']
        for dx,m,sem,pts,kind in [(0,a,sa,pa,'k'),(24,b,sb,pb,'o')]:
            h=m*S
            out.append(f'<rect x="{bx+dx}" y="{yb-h:.1f}" width="20" height="{h:.1f}" class="bar {kind}"/>')
            if sem:
                e=sem*S
                out.append(f'<line x1="{bx+dx+10}" y1="{yb-h-e:.1f}" x2="{bx+dx+10}" y2="{yb-h+min(e,h):.1f}" class="ebar"/>')
                out.append(f'<line x1="{bx+dx+6.5}" y1="{yb-h-e:.1f}" x2="{bx+dx+13.5}" y2="{yb-h-e:.1f}" class="ebar"/>')
            for j,v in enumerate(pts):
                out.append(f'<circle cx="{bx+dx+10+((j%5)-2)*3.6:.1f}" cy="{yb-v*S:.1f}" r="1.7" class="dot {kind}"/>')
        out.append(f'<text x="{bx+22}" y="{yb+12}" class="xlab">{SCL[r["scope"]]}</text>')
        out.append(f'<text x="{bx+22}" y="{yb+24}" class="fc dn">×{rr:.3f}</text>')
        out.append(f'<text x="{bx+22}" y="{yb+34}" class="pv">p {ps(pp)}</text>')
loadpanel(80,166,96,'t','Total CoA pool collapses with knockdown','raw summed peak area · free CoASH + all nine acyl-CoAs','.0f','×10⁶ AUC')
loadpanel(650,166,96,'c','...and the pool re-acylates, so CoASH is a biased denominator','free CoASH as % of that total CoA pool','.1f','')

# ---------- BAND 2: composition, 9 species ----------
PW=124; BW=20; GAP=11; X0=62; yb=438; BH=100
out.append('<rect x="0" y="292" width="1180" height="190" rx="4" class="band"/>')
out.append('<text x="16" y="282" class="sec">Composition of the CoA pool<tspan class="secsub" dx="10">each species as % of total CoA · all three tracer arms pooled, 15 vs 15 · dots are replicates</tspan></text>')
for i,m in enumerate(ORDER):
    x=X0+i*PW; r=rec('pooled',m)
    out.append(f'<text x="{x+(BW*2+GAP)/2}" y="{314}" class="mt">{esc(m.replace("-CoA",""))}</text>')
    K,Ks,O,Os=r['nrmNT'],r['nrmNTsem'],r['nrmKD'],r['nrmKDsem']
    pK,pO=r['nrmNTpts'],r['nrmKDpts']; p=r['nrm_p']
    top=max(max(pK),max(pO),K+Ks,O+Os)*1.22; S=BH/top
    out.append(f'<line x1="{x-5}" y1="{yb}" x2="{x+BW*2+GAP+8}" y2="{yb}" class="axis"/>')
    out.append(f'<line x1="{x-5}" y1="{yb-BH-10}" x2="{x-5}" y2="{yb}" class="axis"/>')
    out.append(f'<text x="{x-8}" y="{yb-BH-4}" class="ytick">{top:.1f}</text>')
    out.append(f'<text x="{x-8}" y="{yb+3}" class="ytick">0</text>')
    for dx,m2,sem,pts,kind in [(0,K,Ks,pK,'k'),(BW+GAP,O,Os,pO,'o')]:
        bx=x+dx; h=m2*S; e=sem*S
        out.append(f'<rect x="{bx}" y="{yb-h:.1f}" width="{BW}" height="{h:.1f}" class="bar {kind}"/>')
        out.append(f'<line x1="{bx+BW/2}" y1="{yb-h-e:.1f}" x2="{bx+BW/2}" y2="{yb-h+min(e,h):.1f}" class="ebar"/>')
        out.append(f'<line x1="{bx+BW/2-3.5}" y1="{yb-h-e:.1f}" x2="{bx+BW/2+3.5}" y2="{yb-h-e:.1f}" class="ebar"/>')
        for j,v in enumerate(pts):
            out.append(f'<circle cx="{bx+BW/2+((j%5)-2)*3.6:.1f}" cy="{yb-v*S:.1f}" r="1.6" class="dot {kind}"/>')
        out.append(f'<text x="{bx+BW/2}" y="{yb+12}" class="xlab">{"shNT" if kind=="k" else "shBCAT1"}</text>')
    fc=r['nrm_log2FC']
    cls='fc up' if (p<0.05 and fc>0) else ('fc dn' if (p<0.05 and fc<0) else 'fc ns')
    out.append(f'<text x="{x+(BW*2+GAP)/2}" y="{yb+26}" class="{cls}">{fc:+.2f}</text>')
    out.append(f'<text x="{x+(BW*2+GAP)/2}" y="{yb+36}" class="pv">p = {ps(p)}</text>')

# ---------- BAND 3: per-tracer consistency ----------
TOP=538; ROW=24; AX0=340; AXW=740
out.append(f'<rect x="0" y="{TOP-18}" width="1180" height="{9*ROW+62}" rx="4" class="band"/>')
out.append(f'<text x="16" y="{TOP-28}" class="sec">Does it hold in every tracer arm?<tspan class="secsub" dx="10">log₂(shBCAT1 / shNT) of the % share, one point per 5 v 5 arm · filled = p &lt; 0.05</tspan></text>')
LO,HI=-1.6,2.0
def sx(v): return AX0+(v-LO)/(HI-LO)*AXW
PT=json.load(open(B+'figS10.json'))['pertracer']
rows=sorted(PT,key=lambda r:r['pooled'][0])
out.append(f'<line x1="{sx(0)}" y1="{TOP-4}" x2="{sx(0)}" y2="{TOP+9*ROW-6}" class="zero"/>')
for t in [-1.5,-1,-0.5,0,0.5,1,1.5,2]:
    out.append(f'<line x1="{sx(t)}" y1="{TOP-4}" x2="{sx(t)}" y2="{TOP+9*ROW-6}" class="grid"/>')
    out.append(f'<text x="{sx(t)}" y="{TOP+9*ROW+10}" class="dbtick">{t:+.1f}</text>')
out.append(f'<text x="{sx(0.2)}" y="{TOP+9*ROW+24}" class="dbaxis">log₂ fold change of share (shBCAT1 / shNT)</text>')
MK={'Iso':('I','ile'),'Val':('V','val'),'Leu':('L','leu')}
for j,r in enumerate(rows):
    yy=TOP+10+j*ROW
    pfc,pp=r['pooled']; pfc_p=pp
    sgn=[1 if r[s][0]>0 else -1 for s in ['Iso','Val','Leu']]
    flip = not(all(v>0 for v in sgn) or all(v<0 for v in sgn))
    out.append(f'<text x="{AX0-108}" y="{yy+3}" class="dblab">{esc(r["met"].replace("-CoA",""))}</text>')
    xs=[sx(r[s][0]) for s in ['Iso','Val','Leu']]
    out.append(f'<line x1="{min(xs)}" y1="{yy}" x2="{max(xs)}" y2="{yy}" class="{"dbline flip" if (pfc_p<0.05 and (flip or (max(r[x][0] for x in ["Iso","Val","Leu"])-min(r[x][0] for x in ["Iso","Val","Leu"]))>1.0)) else "dbline"}"/>')
    out.append(f'<rect x="{sx(pfc)-1.1:.1f}" y="{yy-7}" width="2.2" height="14" class="{"pooledmark sig" if pp<0.05 else "pooledmark"}"/>')
    for s in ['Iso','Val','Leu']:
        fc,p=r[s]; ch,cl=MK[s]
        out.append(f'<circle cx="{sx(fc):.1f}" cy="{yy}" r="5.6" class="tdot t-{cl}{" sig" if p<0.05 else ""}"/>')
        out.append(f'<text x="{sx(fc):.1f}" y="{yy+2.8}" class="tdotl{" sig" if p<0.05 else ""}">{ch}</text>')
    spread=max(r[x][0] for x in ['Iso','Val','Leu'])-min(r[x][0] for x in ['Iso','Val','Leu'])
    if pp>=0.05: tag,tc='no change','ns'
    elif flip: tag,tc='sign flips','warn'
    elif spread>1.0: tag,tc='size varies','warn'
    else: tag,tc='consistent','ok'
    out.append(f'<text x="{AX0+AXW+14}" y="{yy+3}" class="tag {tc}">{tag}</text>')
    out.append(f'<text x="{AX0-200}" y="{yy+3}" class="dbnum">{pfc:+.2f}</text>')
    out.append(f'<text x="{AX0-152}" y="{yy+3}" class="dbnum dim">p {ps(pp)}</text>')
out.append(f'<text x="{AX0-200}" y="{TOP-4}" class="colh">pooled</text>')
out.append(f'<text x="{AX0-152}" y="{TOP-4}" class="colh">15 v 15</text>')
H=TOP+9*ROW+44
open('svg10.txt','w').write(f'<svg viewBox="0 0 1180 {H}" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="shNT versus shBCAT1 CoA pool composition">\n'+'\n'.join(out)+'\n</svg>')
print('svg10 ok',H)
