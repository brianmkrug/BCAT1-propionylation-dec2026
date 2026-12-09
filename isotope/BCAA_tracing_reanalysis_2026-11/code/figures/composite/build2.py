# 2x2 composite: a | b  over  c | d.
# Each panel keeps its own layout; within a row the shorter panel is scaled up to the row
# height and its type scaled down by the same factor, so all four panels print at one text size.
import json, subprocess, os, sys
PAD=3.0; GXB=54.0; GY=54.0; MX=26.0; MY=22.0; IND=30.0
ENV_A=dict(SPA='292',CX0='168',BP='196',BW_='132',BX0='58')   # panel a spacing + panel b grid
ENV_C=dict(CLX='170',CPX='186',CPW='520')
ENV_D=dict(DW='120',DP='212',DX0='104')

def gen(script, fs, extra):
    subprocess.run([sys.executable,'-I',script],check=True,
                   env=dict(os.environ, BARE='1', FS=f'{fs:.6f}', **extra),capture_output=True)
def measure(specs):
    subprocess.run(['node','measure.js']+specs,check=True,capture_output=True)
    return json.load(open('bbox.json'))
def box(b): return (b['x0']-PAD, b['y0']-PAD, b['x1']-b['x0']+2*PAD, b['y1']-b['y0']+2*PAD)
def inner(path,newmarker=None,renameid=None):
    import re
    s=open(path).read()
    if newmarker: s=s.replace('"pah"','"%s"'%newmarker).replace('url(#pah)','url(#%s)'%newmarker)
    k=s.index('<svg'); i=s.index('>',k)+1
    pid=re.search(r'id="([^"]+)"',s[k:i]).group(1)
    body=s[i:s.rindex('</svg>')]
    if renameid: body=body.replace(pid,renameid); pid=renameid
    return pid, body

fsA=fsD=1.0
for it in range(3):
    gen('b17.py',fsA,ENV_A); gen('b21.py',1.0,ENV_C); gen('b18.py',fsD,ENV_D)
    B=measure(['b_s2v2.svg@690','b_s9.svg','b_s11.svg'])
    m=B['b_s2v2.svg@690']
    A=box(m); Bb=box(m['lower']); C=box(B['b_s9.svg']); D=box(B['b_s11.svg'])
    kA=max(A[3],Bb[3])/A[3]; kD=max(C[3],D[3])/D[3]
    fsA=1.0/kA; fsD=1.0/kD
print(f'a {A[2]:.0f}x{A[3]:.0f}  b {Bb[2]:.0f}x{Bb[3]:.0f}  c {C[2]:.0f}x{C[3]:.0f}  d {D[2]:.0f}x{D[3]:.0f}')
print(f'kA={kA:.4f} (type x{fsA:.3f})   kD={kD:.4f} (type x{fsD:.3f})')

R1H=max(A[3]*kA,Bb[3]); R2H=max(C[3],D[3]*kD)
r1=A[2]*kA+Bb[2]; r2=C[2]+D[2]*kD
WC=max(r1,r2)+GXB
GX1=WC-r1; GX2=WC-r2
W=MX+WC+MX+IND; H=MY+R1H+GY+R2H+MY

O=[f'<rect x="0" y="0" width="{W:.1f}" height="{H:.1f}" fill="#ffffff"/>']
def place(pid,body,bx,by,bw,bh,k,px,py):
    O.append(f'<svg id="{pid}" x="{px:.2f}" y="{py:.2f}" width="{bw*k:.2f}" height="{bh*k:.2f}" '
             f'viewBox="{bx:.2f} {by:.2f} {bw:.2f} {bh:.2f}">{body}</svg>')
pa,ba=inner('b_s2v2.svg','pahA')
pb,bb_=inner('b_s2v2.svg','pahB','figS2v2b')
pc,bc=inner('b_s9.svg')
pd,bd=inner('b_s11.svg','pahD')
place(pa,ba,*A,kA, MX, MY)
place(pb,bb_,*Bb,1.0, MX+A[2]*kA+GX1, MY)
y2=MY+R1H+GY
O.append(f'<text x="{MX:.1f}" y="{y2+16:.1f}" class="pl">c</text>')
place(pc,bc,*C,1.0, MX+IND, y2)
O.append(f'<text x="{MX+IND+C[2]+GX2:.1f}" y="{y2+16:.1f}" class="pl">d</text>')
place(pd,bd,*D,kD, MX+IND+C[2]+GX2+IND, y2)

svg=(f'<svg id="figMain2" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W:.1f} {H:.1f}" '
     f'width="{W:.1f}" height="{H:.1f}" role="img" aria-label="Four-panel BCAA composite">'
     '<style>#figMain2 .pl{font-family:"Source Serif 4",Georgia,serif;font-size:19px;font-weight:700;fill:#111}</style>'
     +'\n'.join(O)+'</svg>')
open('composite2.svg','w').write(svg)
json.dump(dict(W=W,H=H,kA=kA,kD=kD),open('layout2.json','w'),indent=1)
print(f'composite2 {W:.0f} x {H:.0f}  aspect {W/H:.2f}')
