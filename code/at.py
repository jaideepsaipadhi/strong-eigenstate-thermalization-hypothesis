import numpy as np,sys
h=1.1
for T in range(2,7):
    n=2*T+1; Nn=2**n
    zd=np.array([[1-2*((s>>(n-1-k))&1) for k in range(n)] for s in range(Nn)])
    E=np.pi/4*(zd[:,:-1]*zd[:,1:]).sum(1)+h*zd.sum(1)
    X=np.array([[0,1],[1,0]]); kick=(np.eye(2)-1j*X)/np.sqrt(2); K=np.array([[1]])
    for _ in range(n): K=np.kron(K,kick)
    U=K@np.diag(np.exp(-1j*E)); Z=np.diag(zd[:,T]).astype(complex)
    A=np.zeros_like(Z); O=Z.copy()
    for t in range(T): A+=O; O=U.conj().T@O@U
    ev=np.linalg.eigvalsh(A/T); print('T=%d support %d: lam_max(A_T)=%.4f lam_min=%.4f'%(T,2*T-1,ev[-1],ev[0]),flush=True)
