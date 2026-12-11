import numpy as np, sys
from scipy.optimize import minimize
h=float(sys.argv[1]); D=int(sys.argv[2]); R=int(sys.argv[3]); seed=int(sys.argv[4])
e=lambda t: np.exp(1j*t); s2=np.sqrt(2)
X=np.array([[0,1],[1,0]],complex);G=(np.eye(2)-1j*X)/s2@np.diag([e(-h),e(h)])
z=np.array([1,-1])
O=np.zeros((2,2,2,2),complex)  # O[kin,kout,s,t] one layer of U as MPO (classical copy bond)
for k in (0,1):
  for t in (0,1):
    for s_ in (0,1): O[k,t,s_,t]=G[s_,t]*e(-np.pi/4*z[k]*z[t])
O2=np.einsum('absu,cdut->acbdst',O,O).reshape(4,4,2,2)       # U^2 per site, bond 4
OO=np.einsum('klsa,lmtb->kmstab',O2,O2)                        # per dimer: (kin,kout,s1,s2,t1,t2)
def unpack(x):
  n=D*D; c=x[:4*n]+1j*x[4*n:]; return c.reshape(2,2,D,D)
def rho(M): return np.max(np.abs(np.linalg.eigvals(M)))
def cost(x):
  N=unpack(x)
  B=np.einsum('kmstab,abij->stkimj',OO,N).reshape(2,2,4*D,4*D)
  TNB=np.einsum('stij,stkl->ikjl',N.conj(),B).reshape(D*4*D,D*4*D)
  TNN=np.einsum('stij,stkl->ikjl',N.conj(),N).reshape(D*D,D*D)
  TBB=np.einsum('stij,stkl->ikjl',B.conj(),B).reshape(16*D*D,16*D*D)
  return 1-rho(TNB)/np.sqrt(rho(TNN)*rho(TBB))
rng=np.random.default_rng(seed); out=[]
for r in range(R):
  res=minimize(cost,rng.normal(size=8*D*D),method='L-BFGS-B',options={'maxiter':600})
  N=unpack(res.x); TNN=np.einsum('stij,stkl->ikjl',N.conj(),N).reshape(D*D,D*D)
  ev=np.sort(np.abs(np.linalg.eigvals(TNN)))[::-1]
  out.append((res.fun,ev[1]/ev[0]))
  if res.fun<1e-6: np.save(f'/tmp/q/cens_{D}_{seed}_{r}.npy',res.x)
for f,g in sorted(out): print(f'infid {f:.1e}  transfer |l2/l1| {g:.3f}')
