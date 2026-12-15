import numpy as np
from scipy.optimize import linprog
def theta(c):
  n=len(c); D=[d for d in range(1,n//2+1) if c[d]==0]
  w=[1 if 2*d==n else 2 for d in D]
  if not D: return 1.0
  A=-np.array([[w[j]*np.cos(2*np.pi*k*d/n) for j,d in enumerate(D)] for k in range(n)])
  r=linprog(-np.array(w,float),A_ub=A,b_ub=np.ones(n),bounds=[(None,None)]*len(D),method='highs')
  return 1-r.fun
t=lambda n:bin(n).count('1')%2
for a in range(4,11):
  P=2**a
  for name,f in (('OR',lambda d:t(d)|t(P-d)),('AND',lambda d:t(d)&t(P-d))):
    c=[0]+[f(d) for d in range(1,P)]
    th=theta(c); print(a,name,round(th,2),round(th/P,4),flush=True)
