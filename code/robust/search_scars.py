# Numerical search for factorized-form (class D) dimer MPS scars of U_h^2 at bond dimension D.
import numpy as np, itertools, sys, scipy.optimize as so
from scipy.linalg import expm
D=int(sys.argv[1]); h=float(sys.argv[2]); starts=int(sys.argv[3]); L=8; rng=np.random.default_rng(int(sys.argv[4]) if len(sys.argv)>4 else 0)
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex)
def kr(o):
    M=np.array([[1]],complex)
    for x in o: M=np.kron(M,x)
    return M
n=2**L;idx=np.arange(n);bits=(idx[:,None]>>(L-1-np.arange(L)))&1;sg=1-2*bits
Dg=np.exp(-1j*np.pi/4*sum(sg[:,j]*sg[:,(j+1)%L] for j in range(L)))
KF=kr([expm(-1j*np.pi/4*X)@expm(-1j*h*Z)]*L); U=KF*Dg[None,:]; U2=U@U
cfgs=bits
def unit(p):
    A=(p[:D*D]+1j*p[D*D:]).reshape(D,D); return expm(1j*(A+A.conj().T)/2)
def mps(p):
    uL=unit(p[:2*D*D]);uR=unit(p[2*D*D:4*D*D]);Q=unit(p[4*D*D:])
    K={(a,b):0.5*(1j)**(a^b)*np.linalg.matrix_power(uL,a)@Q@np.linalg.matrix_power(uR,b) for a in (0,1) for b in (0,1)}
    Ks=np.array([K[(a,b)] for a in (0,1) for b in (0,1)])  # index 2a+b
    A=Ks.copy()
    for m in range(1,L//2): A=np.einsum('pij,qjk->pqik',A,Ks).reshape(-1,D,D)
    tr=np.einsum('pii->p',A)  # index over dimer labels in order (a0b0,a1b1,...)
    psi=tr  # config index: bits a0 b0 a1 b1 ... = sum over dimers (2a+b)*4^(n-1-m) -> matches binary ordering
    return psi,K
def loss(p):
    psi,_=mps(p); nr=np.vdot(psi,psi).real
    if nr<1e-8: return 1.0
    return 1-abs(np.vdot(psi,U2@psi))/nr
found=[]
for s in range(starts):
    r=so.minimize(loss,rng.normal(size=6*D*D),method='L-BFGS-B',options={'maxiter':400})
    if r.fun<1e-7:
        _,K=mps(r.x); E=sum(np.kron(k,k.conj()) for k in K.values()); ev=np.sort(abs(np.linalg.eigvals(E)))[::-1]
        print(f"start {s}: loss {r.fun:.1e}, transfer |eig| top {np.round(ev[:4],4)}",flush=True); found.append(r.x)
    else: print(f"start {s}: loss {r.fun:.3e}",flush=True)
np.save(f'/tmp/scars_D{D}.npy',np.array(found))
