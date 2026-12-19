import numpy as np
from scipy.stats import unitary_group
from scipy.optimize import minimize
d=3;L=6;n=d**L;idx=np.arange(n);dig=(idx[:,None]//d**np.arange(L))%d
w=np.exp(2j*np.pi/d)
rng=np.random.default_rng(3)
def blkstate(A,k):
    psi=A
    for _ in range(L//k-1): psi=np.kron(psi,A)
    return psi/np.linalg.norm(psi)
for sgn in (1,-1):
  ph=np.exp(sgn*2j*np.pi/d*sum(dig[:,j]*dig[:,(j+1)%L] for j in range(L)))
  for t in range(2):
    V=unitary_group.rvs(d,random_state=t+7);K=V
    for _ in range(L-1):K=np.kron(K,V)
    U=K*ph[None,:]
    for k in (2,3):
      for p in (1,2,3,4,6):
        Up=np.linalg.matrix_power(U,p);D=d**k
        f=lambda x: 1-abs(np.vdot(s:=blkstate(x[:D]+1j*x[D:],k),Up@s))
        r=min((minimize(f,rng.normal(size=2*D),method='BFGS') for _ in range(8)),key=lambda r:r.fun)
        print(sgn,t,"k",k,"p",p,f"{r.fun:.1e}",flush=True)
