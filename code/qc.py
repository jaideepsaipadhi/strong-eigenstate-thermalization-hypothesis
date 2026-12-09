import numpy as np, sys
from scipy.sparse.linalg import LinearOperator, eigsh
w=int(sys.argv[1]); h=float(sys.argv[2]); m=2*w+1; n=m+2; Nb=2**m; Nn=2**n
I2=np.eye(2); X=np.array([[0,1],[1,0]])
zd=np.array([[1-2*((s>>(n-1-k))&1) for k in range(n)] for s in range(Nn)])
E=np.pi/4*(zd[:,:-1]*zd[:,1:]).sum(1)+h*zd.sum(1)
kick=(I2-1j*X)/np.sqrt(2); 
# U = K diag: apply via structure: K is tensor product -> use reshape
ph=np.exp(-1j*E)
def kickall(A,side):  # left-multiply A (Nn x Nn) by K (side='L') or right by K^dag
    T=A.reshape([2]*n+[Nn])
    for k in range(n): T=np.tensordot(kick,T,axes=([1],[k])); T=np.moveaxis(T,0,k)
    return T.reshape(Nn,Nn)
def Ud_A_U(A):   # U^dag A U, U = K D
    B=kickall(kickall(A,'L').conj().T,'L').conj().T  # K^dag? compute carefully below
    return B
Kfull=np.array([[1]])
for _ in range(n): Kfull=np.kron(Kfull,kick)
U=Kfull*ph[None,:]; Ud=U.conj().T
def emb(Q): return np.kron(np.kron(I2,Q),I2)
def ptr(M): M=M.reshape(2,Nb,2,2,Nb,2); return np.einsum('aibajb->ij',M)/4
Zc=np.diag([1-2*((s>>(m-1-w))&1) for s in range(Nb)]).astype(complex)
def S(v):
    Q=v.reshape(Nb,Nb); Q=Q-np.trace(Q)/Nb*np.eye(Nb)
    T1=ptr(Ud@emb(Q)@U); T2=ptr(U@emb(Q)@Ud)
    R=(T1+T2)/2; R=R-np.trace(R)/Nb*np.eye(Nb); return R.ravel()
L=LinearOperator((Nb*Nb,Nb*Nb),matvec=S,dtype=complex)
vals,vecs=eigsh(L,k=4,which='LA',tol=1e-8)
idx=np.argsort(vals)[::-1]
print('w=%d support %d:'%(w,m))
for i in idx:
    Q=vecs[:,i].reshape(Nb,Nb); Q=Q/np.sqrt(np.real(np.trace(Q.conj().T@Q))/Nb)
    ov=abs(np.trace(Q.conj().T@Zc))/Nb
    sv=np.linalg.svd(Q,compute_uv=False); print('   lambda %.5f  |<Q,Z>| %.4f  opnorm/HS %.4f  (Pauli string =1, Haar-like ~2)'%(vals[i],ov,sv.max()))
