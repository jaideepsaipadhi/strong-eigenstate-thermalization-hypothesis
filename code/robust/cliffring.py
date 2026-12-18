import numpy as np
from ring import *
for L in (4,8,12):
    u=U(L,np.pi/4,np.pi/4,0.0); n=2**L
    idx=np.arange(n);s=1-2*((idx[:,None]>>np.arange(L))&1)
    Pd=(s[:,0]*s[:,2]).astype(complex)
    # period of U up to phase
    W=u.copy();T=1
    while not np.allclose(np.abs(np.diag(W)),1,atol=1e-9) or not np.allclose(W,np.diag(np.diag(W))*0+W[0,0]*np.eye(n),atol=1e-8):
        W=W@u;T+=1
        if T>400: break
    O=np.diag(Pd);acc=np.zeros((n,n),complex);V=np.eye(n,dtype=complex)
    for t in range(T): acc+=V.conj().T@O@V; V=u@V
    acc/=T; print(L,"period",T,"max eig of Pbar",np.linalg.eigvalsh((acc+acc.conj().T)/2).max().round(6),flush=True)
