# U = (prod_j M_j) * exp(-i pi/4 sum Z_j Z_{j+1}),  M_j arbitrary SU(2) with M_{j+L/2}=M_j.
# Checks: (1) R U R^-1 = c U^-1 with R = D^-1 prod q_j, q_j equatorial Pauli perpendicular to axis of M_j, c=(-i)^L
#         (2) dim ker(U^2 - c) >= 2^(L/2)
import numpy as np
from scipy.stats import unitary_group
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex);Y=1j*X@Z
rng=np.random.default_rng(11)
for L in (6,8,10):
    n=L//2;Ms=[];qs=[]
    for j in range(n):
        M=unitary_group.rvs(2,random_state=rng);M/=np.sqrt(np.linalg.det(M))
        ax=np.array([np.imag(np.trace(P@M)) for P in (X,Y,Z)])   # M = cos - i sin (ax.sigma) up to sign
        th=np.arctan2(ax[1],ax[0])+np.pi/2                      # equatorial direction perpendicular to axis
        q=np.cos(th)*X+np.sin(th)*Y;Ms.append(M);qs.append(q)
        assert np.allclose(q@M@q,M.conj().T)
    Ms=Ms*2;qs=qs*2
    K=np.array([[1.]],complex);Q=np.array([[1.]],complex)
    for j in range(L):K=np.kron(K,Ms[j]);Q=np.kron(Q,qs[j])
    D=2**L;idx=np.arange(D);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
    d=np.exp(-1j*np.pi/4*(zs*np.roll(zs,-1,1)).sum(1));U=K*d[None,:];c=(-1j)**L
    R=np.conj(d)[:,None]*Q
    e1=np.linalg.norm(R@U@np.linalg.inv(R)-c*U.conj().T)
    mu=np.linalg.eigvals(U);dim=int((abs(mu**2-c)<1e-7).sum())
    print('L=%d random half-periodic SU(2) gates: ||R U R^-1 - c U^-1|| = %.1e ; dim ker(U^2-c) = %d  (bound 2^(L/2) = %d)'%(L,e1,dim,2**n))
