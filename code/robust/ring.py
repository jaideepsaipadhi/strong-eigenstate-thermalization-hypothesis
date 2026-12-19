import numpy as np, sys
from scipy.linalg import expm
from scipy.optimize import minimize
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex)
def U(L,J,b,h):
    n=2**L; idx=np.arange(n); bits=(idx[:,None]>>np.arange(L))&1; s=1-2*bits
    zz=sum(s[:,j]*s[:,(j+1)%L] for j in range(L)); zs=s.sum(1)
    diag=np.exp(-1j*J*zz-1j*h*zs)
    k=expm(-1j*b*X); K=k
    for _ in range(L-1): K=np.kron(K,k)
    return K*diag[None,:]
def dimer(A,L):
    psi=A
    for _ in range(L//2-1): psi=np.kron(psi,A)
    return psi/np.linalg.norm(psi)
def best(L,J,b,h,tries=30,rng=np.random.default_rng(1)):
    u=U(L,J,b,h); u2=u@u; best=9
    f=lambda p: 1-abs(np.vdot(d:=dimer(p[:4]+1j*p[4:],L),u2@d))
    for _ in range(tries):
        r=minimize(f,rng.normal(size=8),method='BFGS'); best=min(best,r.fun)
    return best
if __name__=='__main__':
    L=6;pi4=np.pi/4
    for (J,b) in [(pi4,pi4),(pi4,0.6),(0.6,pi4),(0.7,0.7)]:
        print(J,b,[f"{best(L,J,b,h):.2e}" for h in (0.37,1.0)],flush=True)
    