# What happens to the dimer scar when the coupling leaves pi/4?  For each eigenstate of U (momentum-resolved) compute
# the scar observable O = |beta><beta| - 1/4 on bond (0,1) and the half-chain entanglement entropy.
import numpy as np
from scipy.linalg import expm,null_space
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex)
h,b=1.1,0.6;M=expm(-1j*b*X)@expm(-1j*h*Z);g=expm(-1j*np.pi/4*np.kron(Z,Z))
G=g@np.kron(M,M)@g;E=null_space(G-1j*np.eye(4),rcond=1e-9);s=np.array([0,1,-1,0])/np.sqrt(2);e=E@(E.conj().T@np.ones(4));e=e-s*np.vdot(s,e);e/=np.linalg.norm(e)
p=e+np.sqrt(-2*np.linalg.det(e.reshape(2,2))+0j)*s;p/=np.linalg.norm(p);beta=g.conj().T@p
for L in (8,10):
    D=2**L;idx=np.arange(D);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
    K=np.array([[1.]],complex)
    for j in range(L):K=np.kron(K,M)
    perm=np.array([int(''.join(map(str,np.roll(bb,1))),2) for bb in bits]);T=np.zeros((D,D));T[perm,idx]=1
    O=np.kron(np.outer(beta,beta.conj())-np.eye(4)/4,np.eye(D//4));page=(L/2)*np.log(2)-0.5
    for eps in (1e-3,1e-2,3e-2,1e-1,3e-1):
        d=np.exp(-1j*(np.pi/4+eps)*(zs*np.roll(zs,-1,1)).sum(1));U=K*d[None,:]
        w,V=np.linalg.eig(U+0.37*T);V/=np.linalg.norm(V,axis=0)
        ov=np.real(np.einsum('ij,ij->j',V.conj(),O@V))
        S=[]
        for k in range(D):
            sv=np.linalg.svd(V[:,k].reshape(2**(L//2),-1),compute_uv=False)**2;sv=sv[sv>1e-14];S.append(-(sv*np.log(sv)).sum())
        S=np.array(S)
        print('L=%2d  J = pi/4 + %.0e :  max <O> over eigenstates = %.3f (thermal 0, scar 0.75)   min half-chain entropy = %.2f, median %.2f (Page %.2f)'%(L,eps,ov.max(),S.min(),np.median(S),page),flush=True)
