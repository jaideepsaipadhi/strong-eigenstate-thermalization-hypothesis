import numpy as np,time
exec(open('aut.py').read().split('found=0')[0])
T=[[3,3],[3,0],[1,2],[1,2]];out=[0,1,0,1]
for a in (11,12):
  t0=time.time();c=seqf(T,out,a,'AND');print(a,round(theta(c)/len(c),4),round(time.time()-t0),flush=True)
