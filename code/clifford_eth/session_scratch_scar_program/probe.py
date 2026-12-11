import numpy as np, sys
from scipy.optimize import minimize
from scipy.sparse.linalg import eigs, LinearOperator
h=float(sys.argv[1]); p=int(sys.argv[2]); m=int(sys.argv[3]); D=int(sys.argv[4]); restarts=int(sys.argv[5])
X=np.array([[0,1],[1,0]],complex); Z=np.diag([1.,-1.]).astype(complex); I=np.eye(2)
G=(np.cos(np.pi/4)*I-1j*np.sin(np.pi/4)*X)@np.diag([np.exp(-1j*h),np.exp(1j*h)])
O=[I/2**.25, np.sqrt(-1j/np.sqrt(2)+0j)*Z]  # alpha=1/sqrt2, beta=-i/sqrt2
# one-site MPO of U (bond 2): W[k,k'] = G @ O[k'] @ O[k]  (diagonal parts commute)
W=np.zeros((2,2,2,2),complex)
for k in range(2):
  for kp in range(2): W[k,kp]=G@O[kp]@O[k]
def applyW(A):  # A[s,a,b] -> B[s,(k,a),(k',b)]
  d=A.shape[1]; B=np.einsum('kKst,tab->skaKb',W,A).reshape(2,2*d,2*d); return B
def tm(As,Bs):  # transfer over unit cell, as dense matrix
  T=None
  for A,B in zip(As,Bs):
    t=np.einsum('sab,scd->acbd',A.conj(),B).reshape(A.shape[1]*B.shape[1],A.shape[2]*B.shape[2])
    T=t if T is None else T@t
  return T
def lam(T): return np.max(np.abs(np.linalg.eigvals(T)))
def unpack(x):
  x=x[:len(x)//2]+1j*x[len(x)//2:]; return [x[i*2*D*D:(i+1)*2*D*D].reshape(2,D,D) for i in range(p)]
def cost(x):
  As=unpack(x); Bs=As
  for _ in range(m): Bs=[applyW(B) for B in Bs]
  # shift: after m steps the operator is TI so no shift needed for period-p cell of U^m
  f=lam(tm(As,Bs))/np.sqrt(lam(tm(As,As))*lam(tm(Bs,Bs)))
  return 1-f
best=1;rng=np.random.default_rng(1)
for r in range(restarts):
  x0=rng.normal(size=4*p*D*D)
  res=minimize(cost,x0,method='L-BFGS-B',options={'maxiter':400})
  best=min(best,res.fun)
print(f"h={h} cell={p} U^{m} D={D}: min per-cell infidelity {best:.3e}")
