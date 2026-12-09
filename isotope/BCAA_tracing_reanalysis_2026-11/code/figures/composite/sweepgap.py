import subprocess,os,sys,shutil
BR=dict(IPX='-58',IAX='18',LA1='-52',LA2='46',L5A='10',L5B='82')
c=[]
for bp in (196,180,168,158,150,144):
    e=dict(BR,SPA='238',CX0='136',BP=str(bp),BW_='132',BX0='58',NOENZ='1')
    subprocess.run([sys.executable,'-I','b17.py'],check=True,env=dict(os.environ,BARE='1',FS='1',**e),capture_output=True)
    shutil.copy('b_s2v2.svg',f'gb_{bp}.svg'); c.append(f'gb_{bp}.svg')
for dp in (212,192,176,164,154,146):
    e=dict(DP=str(dp),DW='120',DX0='104',NOENZ='1')
    subprocess.run([sys.executable,'-I','b18.py'],check=True,env=dict(os.environ,BARE='1',FS='1',**e),capture_output=True)
    shutil.copy('b_s11.svg',f'gd_{dp}.svg'); c.append(f'gd_{dp}.svg')
subprocess.run(['node','batchchk.js']+c,check=True)
