import json, subprocess, os, re, sys
PAD=3.0            # bleed around each measured bbox
GX=56.0; GY=48.0   # gutter between columns, gap between c and d
MX=26.0; MY=22.0   # outer margin
IND=34.0           # indent inside the right column for the c/d panel letters

def gen(script, fs):
    env=dict(os.environ, BARE='1', FS=f'{fs:.6f}')
    subprocess.run([sys.executable,'-I',script],check=True,env=env,capture_output=True)

def measure(files):
    subprocess.run(['node','measure.js']+files,check=True,capture_output=True)
    return json.load(open('bbox.json'))

def inner(path, newmarker=None):
    import re as _re
    s=open(path).read()
    if newmarker: s=s.replace('"pah"','"%s"'%newmarker).replace('url(#pah)','url(#%s)'%newmarker)
    k=s.index('<svg'); i=s.index('>',k)+1
    pid=_re.search(r'id="([^"]+)"',s[k:i]).group(1)
    j=s.rindex('</svg>')
    return pid, s[i:j]

def box(b): return (b['x0']-PAD, b['y0']-PAD, b['x1']-b['x0']+2*PAD, b['y1']-b['y0']+2*PAD)

# pass 1: natural fonts everywhere, get the shapes
FS_C=0.82   # panel c type runs larger than b/d at natural size; bring it to the same family
gen('b18.py',1.0); gen('b21.py',FS_C); gen('b17.py',1.0)
B=measure(['b_s2v2.svg','b_s9.svg','b_s11.svg'])
ax,ay,aw,ah = box(B['b_s2v2.svg'])
cx_,cy_,cw,ch = box(B['b_s9.svg'])
dx_,dy_,dw,dh = box(B['b_s11.svg'])
kL=(ch+GY+dh)/ah
print(f'pass1  A {aw:.0f}x{ah:.0f}  C {cw:.0f}x{ch:.0f}  D {dw:.0f}x{dh:.0f}   kL={kL:.4f}')

# pass 2: shrink panel a/b type by 1/kL so every panel renders at the same text size
for _ in range(2):
    gen('b17.py', 1.0/kL)
    B=measure(['b_s2v2.svg','b_s9.svg','b_s11.svg'])
    ax,ay,aw,ah = box(B['b_s2v2.svg'])
    kL=(ch+GY+dh)/ah
print(f'pass2  A {aw:.0f}x{ah:.0f}  kL={kL:.4f}  (panel a/b type scaled {1/kL:.4f})')

AW=aw*kL; AH=ah*kL
RW=max(cw,dw)+IND
W=MX+AW+GX+RW+MX
H=MY+max(AH, ch+GY+dh)+MY
RX=MX+AW+GX

O=[]
O.append(f'<rect x="0" y="0" width="{W:.1f}" height="{H:.1f}" fill="#ffffff"/>')
pidA,bodyA=inner("b_s2v2.svg","pahA")
O.append(f'<svg id="{pidA}" x="{MX:.2f}" y="{MY:.2f}" width="{AW:.2f}" height="{AH:.2f}" '
         f'viewBox="{ax:.2f} {ay:.2f} {aw:.2f} {ah:.2f}">{bodyA}</svg>')
for letter,(bx,by,bw,bh),f,mk,oy in [('c',(cx_,cy_,cw,ch),'b_s9.svg',None,0.0),
                                     ('d',(dx_,dy_,dw,dh),'b_s11.svg','pahD',ch+GY)]:
    px=RX+IND; py=MY+oy
    O.append(f'<text x="{RX:.1f}" y="{py+15:.1f}" class="pl">{letter}</text>')
    pid,body=inner(f,mk)
    O.append(f'<svg id="{pid}" x="{px:.2f}" y="{py:.2f}" width="{bw:.2f}" height="{bh:.2f}" '
             f'viewBox="{bx:.2f} {by:.2f} {bw:.2f} {bh:.2f}">{body}</svg>')

svg=(f'<svg id="figMain" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W:.1f} {H:.1f}" '
     f'width="{W:.1f}" height="{H:.1f}" role="img" '
     f'aria-label="Composite figure: BCAA carbon map and node enrichment, CoA pool effect size, and pool with labelled fraction">'
     '<style>#figMain .pl{font-family:"Source Serif 4",Georgia,serif;font-size:19px;font-weight:700;fill:#111}</style>'
     +'\n'.join(O)+'</svg>')
open('composite.svg','w').write(svg)
json.dump(dict(W=W,H=H,kL=kL,AW=AW,AH=AH,RW=RW),open('layout.json','w'),indent=1)
print(f'composite {W:.0f} x {H:.0f}   aspect {W/H:.2f}')
