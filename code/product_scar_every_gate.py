# For EVERY single-qubit gate M: U = M^{(x)L} D, D = prod exp(-i pi/4 Z_j Z_{j+1}), L even.
# G = g (M x M) g, g = exp(-i pi/4 ZZ), has eigenvalue i on span(singlet, e); that plane contains product vectors |a,b>, |b,a>.
# psi = prod over bonds (2m,2m+1) of g^{-1}|b,a>  satisfies U^2 psi = (-i)^L psi.
import numpy as np
from scipy.stats import unitary_group
from scipy.linalg import expm,null_space
Z=np.diag([1.,-1]).astype(complex);g=expm(-1j*np.pi/4*np.kron(Z,Z))
rng=np.random.default_rng(2)
for trial in range(4):
    M=unitary_group.rvs(2,random_state=rng);M/=np.sqrt(np.linalg.det(M))
    G=g@np.kron(M,M)@g;ev=np.linalg.eigvals(G)
    E=null_space(G-1j*np.eye(4),rcond=1e-9);assert E.shape[1]>=2
    s=np.array([0,1,-1,0])/np.sqrt(2);e=E@(E.conj().T@np.ones(4));e=e-s*np.vdot(s,e);e/=np.linalg.norm(e)
    dE=np.linalg.det(e.reshape(2,2));gam=np.sqrt(-2*dE+0j)
    p=e+gam*s;p/=np.linalg.norm(p);sv=np.linalg.svd(p.reshape(2,2),compute_uv=False)
    beta=g.conj().T@p
    line='gate %d: spec(G)/i = %s ; dim E_i=%d ; Schmidt2 of p=%.1e'%(trial,np.round(ev/1j,3),E.shape[1],sv[1])
    for L in (8,10):
        psi=np.array([1.+0j])
        for m in range(L//2):psi=np.kron(psi,beta)
        D=2**L;idx=np.arange(D);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
        d=np.exp(-1j*np.pi/4*(zs*np.roll(zs,-1,1)).sum(1))
        def U(v):
            T=(d*v).reshape([2]*L)
            for j in range(L):T=np.moveaxis(np.tensordot(M,np.moveaxis(T,j,0),axes=(1,0)),0,j)
            return T.reshape(-1)
        c=(-1j)**L;u1=U(psi);r=np.linalg.norm(U(u1)-c*psi)
        O=np.kron(np.outer(beta,beta.conj())-np.eye(4)/4,np.eye(D//4))
        vals=[]
        for sg in (1,-1):
            phi=psi+sg*u1/np.sqrt(c+0j);nn=np.linalg.norm(phi)
            if nn>1e-9:phi/=nn;vals.append(np.real(np.vdot(phi,O@phi)))
        line+=' | L=%d: ||U^2 psi - c psi||=%.1e, <O> in the two U-eigenvectors: %s, overlap |<psi|U psi>|=%.1e'%(L,r,np.round(vals,3),abs(np.vdot(psi,u1)))
    print(line)
