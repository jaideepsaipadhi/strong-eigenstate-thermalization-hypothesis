import numpy as np
from ring import *
from scipy.optimize import minimize
P=[np.eye(2),X,np.array([[0,-1j],[1j,0]]),Z]
def run(L,J,b,h,rng=np.random.default_rng(2)):
    u=U(L,J,b,h);u2=u@u
    f=lambda p: 1-abs(np.vdot(d:=dimer(p[:4]+1j*p[4:],L),u2@d))
    r=min((minimize(f,rng.normal(size=8),method='BFGS') for _ in range(20)),key=lambda r:r.fun)
    A=r.x[:4]+1j*r.x[4:];A/=np.linalg.norm(A)
    ex={ (a,c):np.vdot(A,np.kron(P[a],P[c])@A).real for a in range(4) for c in range(4) if a+c}
    top=sorted(ex.items(),key=lambda t:-abs(t[1]))[:3]
    return r.fun,top
for L in (6,8):
  for b in (0.3,0.6,1.1):
    for h in (0.37,1.0):
      e,t=run(L,np.pi/4,b,h); print(L,b,h,f"{e:.1e}",[(k,round(v,3)) for k,v in t],flush=True)
