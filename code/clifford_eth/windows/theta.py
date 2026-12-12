exec(open('/tmp/cl/ringclq.py').read().split('for word,s0 in')[0].replace('  # greedy clique','  return T,D\n  # greedy clique'))
import numpy as np
from scipy.optimize import linprog
def theta(T,D):
  # symmetric f on Z_T: vars f(0..H), H=T//2; f(0)=1, f(d)=0 for d in D; fhat(k)=sum_x f(x)cos(2pi kx/T)>=0
  H=T//2;w=np.array([1]+[2]*(H-1)+([1] if T%2==0 else [2]),float)
  x=np.arange(H+1);ks=np.arange(H+1)
  C=np.cos(2*np.pi*np.outer(ks,x)/T)*w
  bounds=[(1,1)]+[(0,0) if D[d] else (None,None) for d in range(1,H+1)]
  r=linprog(-w,A_ub=-C,b_ub=np.zeros(H+1),bounds=bounds,method='highs')
  return -r.fun
for word,s0 in (('XXZXIX',1),('XYZXY',0),('XIYYZY',1),('ZZZXY',0)):
  out=[]
  for q in (32,64,128,256,512):
    T,D=run(word,s0,q);th=theta(T,D);out.append((q,T,round((th/T)**.5,4)))
  print(word,s0,'(cells,T, upper bound sqrt(theta/T))',out,flush=True)
