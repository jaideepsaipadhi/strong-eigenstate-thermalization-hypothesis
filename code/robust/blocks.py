import numpy as np
from ring import U
from scipy.optimize import minimize
def blk(A,L,k):
    psi=A
    for _ in range(L//k-1): psi=np.kron(psi,A)
    return psi/np.linalg.norm(psi)
def search(J,b,h,k,n,L,tries=12,rng=np.random.default_rng(5)):
    u=np.linalg.matrix_power(U(L,J,b,h),n); d=2**k
    f=lambda p: 1-abs(np.vdot(s:=blk(p[:d]+1j*p[d:],L,k),u@s))
    best=min((minimize(f,rng.normal(size=2*d),method='L-BFGS-B') for _ in range(tries)),key=lambda r:r.fun)
    return best.fun,best.x
for (J,b,h) in [(0.6,0.9,0.37),(0.5,0.7,0.2)]:
  for k in (2,3,4):
    L=2*k if k>2 else 6
    for n in (1,2,3,4):
      e,_=search(J,b,h,k,n,L); print(J,b,h,"k",k,"n",n,"L",L,f"{e:.2e}",flush=True)
