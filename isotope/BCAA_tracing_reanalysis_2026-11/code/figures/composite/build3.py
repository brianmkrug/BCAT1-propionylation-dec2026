# Page-targeted build. Every panel is generated at its collision floor with a flat
# type scale, then the composite is emitted at TRUE POINT dimensions for a chosen
# page width, so the font-size numbers in the file are the printed point sizes.
import json, subprocess, os, sys, re
PAGE_W_IN=6.85; PAGE_H_IN=9.0
W_PT=PAGE_W_IN*72; H_PT=PAGE_H_IN*72
FMIN,FMAX='9','11.5'
PAD=3.0; G=56.0; MX=10.0; MY=10.0; IND=26.0
ENV_AB=dict(SPA='268',CX0='154',BP='180',BW_='122',BX0='54',FMIN=FMIN,FMAX=FMAX)
ENV_C =dict(CLX='140',CPX='156',CPW='330',FMIN=FMIN,FMAX=FMAX)
ENV_D =dict(DP='170',DW='98',DX0='84',FMIN=FMIN,FMAX=FMAX)

def gen(script,env):
    subprocess.run([sys.executable,'-I',script],check=True,env=dict(os.environ,BARE='1',FS='1',**env),capture_output=True)
def measure(specs):
    subprocess.run(['node','measure.js']+specs,check=True,capture_output=True)
    return json.load(open('bbox.json'))
def box(b): return (b['x0']-PAD,b['y0']-PAD,b['x1']-b['x0']+2*PAD,b['y1']-b['y0']+2*PAD)
def inner(path,mk=None,rid=None):
    s=open(path).read()
    if mk: s=s.replace('"pah"','"%s"'%mk).replace('url(#pah)','url(#%s)'%mk)
    k=s.index('<svg'); i=s.index('>',k)+1
    pid=re.search(r'id="([^"]+)"',s[k:i]).group(1)
    body=s[i:s.rindex('</svg>')]
    if rid: body=body.replace(pid,rid); pid=rid
    return pid,body

gen('b17.py',ENV_AB); gen('b21.py',ENV_C); gen('b18.py',ENV_D)
M=measure(['b_s2v2.svg@690','b_s9.svg','b_s11.svg'])
A=box(M['b_s2v2.svg@690']); B=box(M['b_s2v2.svg@690']['lower'])
C=box(M['b_s9.svg']); D=box(M['b_s11.svg'])
SRC={'a':('b_s2v2.svg','pahA',None,A),'b':('b_s2v2.svg','pahB','figS2v2b',B),
     'c':('b_s9.svg',None,None,C),'d':('b_s11.svg','pahD',None,D)}
print('panel floors:', {k:(round(v[3][2]),round(v[3][3])) for k,v in SRC.items()})

def emit(name,rows,title):
    Wu=max(sum(SRC[n][3][2] for n in r)+G*(len(r)-1) for r in rows)+2*MX+IND
    Hu=sum(max(SRC[n][3][3] for n in r) for r in rows)+G*(len(rows)-1)+2*MY
    k=min(W_PT/Wu,H_PT/Hu)
    O=[f'<rect x="0" y="0" width="{Wu:.1f}" height="{Hu:.1f}" fill="#ffffff"/>']
    y=MY
    for r in rows:
        x=MX
        for n in r:
            f,mk,rid,bx=SRC[n]
            pid,body=inner(f,mk,rid)
            O.append(f'<text x="{x:.1f}" y="{y+13:.1f}" class="pl">{n}</text>')
            O.append(f'<svg id="{pid}" x="{x+IND:.2f}" y="{y:.2f}" width="{bx[2]:.2f}" height="{bx[3]:.2f}" '
                     f'viewBox="{bx[0]:.2f} {bx[1]:.2f} {bx[2]:.2f} {bx[3]:.2f}">{body}</svg>')
            x+=bx[2]+G
        y+=max(SRC[n][3][3] for n in r)+G
    svg=(f'<svg id="{name}" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {Wu:.1f} {Hu:.1f}" '
         f'width="{Wu*k:.1f}pt" height="{Hu*k:.1f}pt" role="img" aria-label="{title}">'
         f'<style>#{name} .pl{{font-family:"Source Serif 4",Georgia,serif;font-size:15px;font-weight:700;fill:#111}}</style>'
         +'\n'.join(O)+'</svg>')
    open(name+'.svg','w').write(svg)
    print(f'  {name:12s} {Wu:5.0f}x{Hu:5.0f} u -> {Wu*k/72:.2f} x {Hu*k/72:.2f} in,  smallest type {9*k:.2f} pt')
    return dict(name=name,Wu=Wu,Hu=Hu,k=k,pt=9*k,win=Wu*k/72,hin=Hu*k/72)

print(f'\npage box {PAGE_W_IN} x {PAGE_H_IN} in')
R=[emit('figTight',[['a','b'],['c','d']],'Four-panel BCAA composite, tightest 2x2'),
   emit('figSplit1',[['a'],['b']],'BCAA carbon map and node enrichment'),
   emit('figSplit2',[['c'],['d']],'CoA pool effect size and pool with labelled fraction')]
json.dump(R,open('layout3.json','w'),indent=1)
