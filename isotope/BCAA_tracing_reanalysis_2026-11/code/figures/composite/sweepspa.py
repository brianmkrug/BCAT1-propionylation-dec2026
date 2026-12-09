import subprocess,os,sys,shutil
BR=dict(IPX='-58',IAX='18',LA1='-52',LA2='46',L5A='10',L5B='82')
c=[]
for spa,cx0 in [(292,168),(262,150),(238,136),(218,124),(202,116),(188,108)]:
    e=dict(BR,SPA=str(spa),CX0=str(cx0),BP='196',BW_='132',BX0='58')
    subprocess.run([sys.executable,'-I','b17.py'],check=True,env=dict(os.environ,BARE='1',FS='1',**e),capture_output=True)
    shutil.copy('b_s2v2.svg',f'sp_{spa}.svg'); c.append(f'sp_{spa}.svg')
subprocess.run(['node','batchchk.js']+c,check=True)
subprocess.run(['node','measure.js']+[x+'@690' for x in c],check=True)
