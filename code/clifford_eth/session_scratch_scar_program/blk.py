import numpy as np, sys
from scipy.optimize import minimize
h=float(sys.argv[1]); p=int(sys.argv[2]); m=int(sys.argv[3]); L=int(sys.argv[4]); R=int(sys.argv[5])
X=np.array([[0,1],[1,0]],complex)
G=(np.eye(2)-1j*X)/np.sqrt(2)@np.diag([np.exp(-1j*h),np.exp(1j*h)])
idx=np.arange(2**L); sg=1-2*np.array([(idx>>(L-1-j))&1 for j in range(L)])
zz=np.exp(-1j*np.pi/4*sum(sg[j]*sg[(j+1)%L] for j in range(L)))
def U(v):
  v=(zz*v).reshape([2]*L)
  for j in range(L): v=np.moveaxis(np.tensordot(G,v,axes=([1],[j])),0,j)
  return v.reshape(-1)
nb=L//p
def state(x):
  phi=x[:2**p]+1j*x[2**p:]; phi/=np.linalg.norm(phi)
  psi=np.ones(1,complex)
  for _ in range(nb): psi=np.kron(psi,phi)
  return psi,phi
def cost(x):
  psi,_=state(x); w=psi
  for _ in range(m): w=U(w)
  return 1-abs(np.vdot(psi,w))**(1/nb)
rng=np.random.default_rng(3); best=(1,None)
for r in range(R):
  res=minimize(cost,rng.normal(size=2**(p+1)),method='L-BFGS-B')
  if res.fun<best[0]: best=(res.fun,res.x)
_,phi=state(best[1])
s=np.linalg.svd(phi.reshape(2,-1),compute_uv=False)**2
print(f'h={h} block p={p} U^{m} L={L}: best per-block infidelity {best[0]:.2e}, first-site Schmidt {np.round(s,3)}')
