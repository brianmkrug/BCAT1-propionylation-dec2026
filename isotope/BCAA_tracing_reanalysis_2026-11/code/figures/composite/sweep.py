import subprocess, os, sys, json, shutil
def run(script, env, out):
    subprocess.run([sys.executable,'-I',script],check=True,env=dict(os.environ,BARE='1',**env),capture_output=True)
    shutil.copy({'b17.py':'b_s2v2.svg','b18.py':'b_s11.svg','b21.py':'b_s9.svg'}[script], out)
panel=sys.argv[1]; FM=dict(FMIN=sys.argv[2],FMAX=sys.argv[3])
cands=[]
if panel=='d':
    for dp,dw,dx in [(212,120,104),(196,112,96),(182,104,90),(170,98,84),(160,92,80),(152,88,76)]:
        cands.append((f'c_d_{dp}.svg',dict(DP=str(dp),DW=str(dw),DX0=str(dx),**FM),'b18.py'))
elif panel=='c':
    for lx,px,pw in [(206,222,520),(176,192,440),(156,172,380),(140,156,330),(128,144,290),(118,134,255)]:
        cands.append((f'c_c_{pw}.svg',dict(CLX=str(lx),CPX=str(px),CPW=str(pw),**FM),'b21.py'))
elif panel=='ab':
    for spa,cx0,bp,bw,bx in [(292,168,196,132,58),(268,154,180,122,54),(246,142,166,112,50),(228,132,154,104,46),(212,122,144,97,43),(198,114,134,90,40)]:
        cands.append((f'c_ab_{spa}.svg',dict(SPA=str(spa),CX0=str(cx0),BP=str(bp),BW_=str(bw),BX0=str(bx),**FM),'b17.py'))
files=[]
for out,env,script in cands:
    run(script,env,out); files.append(out)
    json.dump(env,open(out+'.json','w'))
subprocess.run(['node','batchchk.js']+files,check=True)
