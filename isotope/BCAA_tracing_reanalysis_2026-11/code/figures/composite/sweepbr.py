import subprocess,os,sys,shutil
FM={}
cands=[]
# (IPX,IAX, LA1,LA2,L5A,L5B)
for tag,v in [('orig',(-78,86,-92,74,30,134)),
              ('t1',(-70,40,-66,58,18,98)),
              ('t2',(-64,28,-58,52,14,90)),
              ('t3',(-58,18,-52,46,10,82)),
              ('t4',(-54,10,-46,40,6,74))]:
    e=dict(IPX=str(v[0]),IAX=str(v[1]),LA1=str(v[2]),LA2=str(v[3]),L5A=str(v[4]),L5B=str(v[5]),
           SPA='292',CX0='168',BP='196',BW_='132',BX0='58')
    subprocess.run([sys.executable,'-I','b17.py'],check=True,env=dict(os.environ,BARE='1',FS='1',**e),capture_output=True)
    shutil.copy('b_s2v2.svg',f'br_{tag}.svg'); cands.append(f'br_{tag}.svg')
subprocess.run(['node','batchchk.js']+cands,check=True)
