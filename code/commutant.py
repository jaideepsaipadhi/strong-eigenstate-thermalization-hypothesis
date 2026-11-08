import numpy as np
from mt_norm import kron, I, X, Z
def ring_ops(L):
    N=2**L; idx=np.arange(N); bits=(idx[:,None]>>(L-1-np.arange(L)))&1; z=1-2*bits
    E=np.pi/4*(z*np.roll(z,-1,axis=1)).sum(1)
    U0=kron([np.cos(np.pi/4)*I-1j*np.sin(np.pi/4)*X]*L)@np.diag(np.exp(-1j*E))
    Zt=np.diag(z.sum(1).astype(float))
    sh=((idx<<1)|(idx>>(L-1)))&(N-1); T=np.zeros((N,N)); T[sh,idx]=1
    return U0,Zt,T
def comm_dim(mats,N):
    rows=[np.kron(A,np.eye(N))-np.kron(np.eye(N),A.T) for A in mats]   # vec(AX-XA)
    M=np.vstack(rows); s=np.linalg.svd(M,compute_uv=False)
    return int((s<1e-8*s[0]).sum()) + max(0,N*N-len(s))
if __name__=="__main__":
 for L in (3,4,5,6):
    U0,Zt,T=ring_ops(L); N=2**L
    d_all=comm_dim([U0,Zt,T],N); d_T=comm_dim([T],N)
    print(f"L={L}: dim commutant{{U0,Ztot,T}} = {d_all}   (dim span{{T^k}} = {L}; dim commutant{{T}} = {d_T})",flush=True)
