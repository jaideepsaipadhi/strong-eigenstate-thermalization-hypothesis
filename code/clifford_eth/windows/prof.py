import os,time,sys
os.environ['QCA_POWER']='3';sys.argv=['x','depth6_survivor','1']
src=open('/tmp/cl/gen_ss.py').read().split('T0=time.time()')[0]
t=time.time()
parts=src.split("import sympy as sp")
exec(parts[0]);print('M built',time.time()-t,flush=True)
print('max exp',max(abs(e) for r in M for c in r for e in c),flush=True)
