"""python run.py jobs.json nworkers names... : keep at most n fits running"""
import sys,json,subprocess,time,os
f,n,names=sys.argv[1],int(sys.argv[2]),sys.argv[3:]; names=names or list(json.load(open(f))); P={}; here=os.path.dirname(os.path.abspath(__file__))
while names or P:
    for k in list(P):
        if P[k].poll() is not None: print(k,'exit',P[k].returncode,time.strftime('%H:%M'),flush=True); del P[k]
    while names and len(P)<n:
        k=names.pop(0); os.makedirs('logs',exist_ok=True); P[k]=subprocess.Popen([sys.executable,os.path.join(here,'fit.py'),f,k],stdout=open(f'logs/{k}.txt','w'),stderr=subprocess.STDOUT,creationflags=0x4000)
    time.sleep(3)
