import numpy as np
from scipy.linalg import expm
import realize_cycle as rc   # uses h=0.7, L=8 grid; rebuild for general L
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex);H=np.array([[1,1],[1,-1]])/np.sqrt(2)
for h in (0.3,0.7,1.1):
  for L in (8,10,12):
    n=2**L;idx=np.arange(n);sg=1-2*((idx[:,None]>>(L-1-np.arange(L)))&1)
    D=np.exp(-1j*np.pi/4*sum(sg[:,j]*sg[:,(j+1)%L] for j in range(L)))
    kf=expm(-1j*np.pi/4*X)@expm(-1j*h*Z)
    def U(v):
        v=(D*v).reshape([2]*L)
        for j in range(L): v=np.moveaxis(np.tensordot(kf,v,axes=([1],[j])),0,j)
        return v.reshape(-1)
    uL=expm(-2j*h*Z);uR=expm(2j*h*Z);Q=H
    Ks=[0.5*(1j)**(a^b)*np.linalg.matrix_power(uL,a)@Q@np.linalg.matrix_power(uR,b) for a in (0,1) for b in (0,1)]
    A=np.array(Ks)
    for m in range(1,L//2): A=np.einsum('pij,qjk->pqik',A,np.array(Ks)).reshape(-1,2,2)
    psi=np.einsum('pii->p',A); psi/=np.linalg.norm(psi)
    u=U(psi); u2=U(u)
    lam=np.vdot(psi,u2)
    z=lambda v: np.vdot(v,sg[:,0]*v).real
    best=0
    for s in (1,-1):   # U-eigvecs: psi + s*Upsi/sqrt(lam)
        e=psi+s*u/np.sqrt(lam); e/=np.linalg.norm(e); best=max(best,abs(z(e)))
    print(f"h={h} L={L}: |U^2 fidelity|={abs(lam):.6f} <Z0>_phi={z(psi):+.4f} <Z0>_Uphi={z(u):+.4f} overlap|<phi|Uphi>|={abs(np.vdot(psi,u)):.3f} max U-eig |<Z0>|={best:.4f}")
