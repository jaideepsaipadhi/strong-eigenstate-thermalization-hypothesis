import numpy as np, sys, itertools
from scipy.optimize import minimize
from scipy.stats import unitary_group
N2=int(sys.argv[1]); Lw=int(sys.argv[2]); tmin,tmax=int(sys.argv[3]),int(sys.argv[4]); seed=int(sys.argv[5]) if len(sys.argv)>5 else 0
N=2*N2; np.random.seed(seed)
u0=np.kron(np.diag([1.,-1.]),np.eye(N2)).astype(complex)
Hy=np.kron(np.array([[1,-1],[1,1]])/np.sqrt(2),np.eye(N2))
Wp=unitary_group.rvs(N2,random_state=seed); Wm=unitary_group.rvs(N2,random_state=seed+100)
W=np.block([[Wp,np.zeros((N2,N2))],[np.zeros((N2,N2)),Wm]])
R=Hy@W; Rd=R.conj().T
def ev_t(t):   # u_t = R^{-t} u0 R^{t}  (Heisenberg, like Z(t)=U^dag^t Z U^t)
    O=u0.copy()
    for _ in range(abs(t)): O = (Rd@O@R) if t>0 else (R@O@Rd)
    return O
orb={t:ev_t(t) for t in range(tmin,tmax+1)}
print('check {u0,u1}:',np.abs(orb[0]@orb[1]+orb[1]@orb[0]).max(),' {u0,u2} norm:',np.abs(np.linalg.eigvalsh(orb[0]@orb[2]+orb[2]@orb[0])).max() if 2 in orb else None)
Dl=[]; seen=set()
for L in range(1,Lw+1):
    for wd in itertools.product(range(tmin,tmax+1),repeat=L):
        if any(wd[i]==wd[i+1] for i in range(L-1)): continue
        key=min(wd,wd[::-1])
        if key in seen: continue
        seen.add(key)
        Wd=np.eye(N,dtype=complex)
        for t in wd: Wd=Wd@orb[t]
        for b in ((Wd+Wd.conj().T)/2, 1j*(Wd-Wd.conj().T)/2):
            if np.abs(b).max()>1e-9: Dl.append((Rd@b@R-b).astype(np.complex64))
D=np.array(Dl); del Dl
def f(x,beta):
    M=u0+np.tensordot(x.astype(np.float32),D,1).astype(complex); e,Vv=np.linalg.eigh(M); mx=e[-1]; wt=np.exp(beta*(e-mx)); Zp=wt.sum()
    Rr=(Vv*wt)@Vv.conj().T/Zp; g=np.real(np.einsum('kij,ji->k',D,Rr)); return mx+np.log(Zp)/beta,g
x=np.zeros(len(D))
for beta in (20,200,2000): x=minimize(f,x,args=(beta,),jac=True,method='L-BFGS-B',options={'maxiter':1500}).x
print('universal N=%d times %d..%d words<=%d (%d dirs): bound %.4f'%(N,tmin,tmax,Lw,len(D),np.linalg.eigvalsh(u0+np.tensordot(x.astype(np.float32),D,1).astype(complex))[-1]),flush=True)
