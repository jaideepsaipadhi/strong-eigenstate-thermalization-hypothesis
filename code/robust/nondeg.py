import numpy as np
from scipy.linalg import expm
X=np.array([[0,1],[1,0]]);Z=np.diag([1,-1])
V=expm(-1j*0.45*X)@expm(-1j*0.3*Z)@expm(-1j*0.2*X)
for L in (8,10,12):
    n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1
    cz=np.ones(n)
    for j in range(L): cz*=np.where(bits[:,j]&bits[:,(j+1)%L],-1,1)
    K=V
    for _ in range(L-1):K=np.kron(K,V)
    U=K*cz[None,:]
    w,E=np.linalg.eig(U)
    sh=(np.roll(bits,1,axis=1)*(1<<np.arange(L))).sum(1)
    # bond ZZ+XX+YY witnesses: find eigenvector (with degeneracy resolution vs shift) maximizing any of them
    gaps=np.abs(np.angle(w[:,None]/w[None,:]));np.fill_diagonal(gaps,9)
    mult=(gaps<1e-8).sum(1)+1
    print(L,"eigenvalue multiplicities histogram",dict(zip(*np.unique(mult,return_counts=True))),flush=True)
