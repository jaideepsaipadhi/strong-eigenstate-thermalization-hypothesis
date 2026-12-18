import numpy as np
from scipy.linalg import expm, null_space
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
V=expm(-1j*0.45*X)@expm(-1j*0.3*Z)@expm(-1j*0.2*X); V=V/np.sqrt(np.linalg.det(V))
for L in (6,8,10,12):
    n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1
    cz=np.ones(n)
    for j in range(L): cz*=np.where(bits[:,j]&bits[:,(j+1)%L],-1,1)
    K=V
    for _ in range(L-1):K=np.kron(K,V)
    U=K*cz[None,:]
    def tavg(P):
        d=np.zeros((n,n),complex)
        for j in range(L):
            ops=[np.eye(2)]*L;ops[j]=P;M=ops[L-1]
            for q in range(L-2,-1,-1):M=np.kron(M,ops[q])
            d+=M
        return d/L
    res=[]
    for sgn in (1,-1):
        w,E=np.linalg.eig(U); Q=E[:,np.abs(w-sgn)<1e-8]; Q,_=np.linalg.qr(Q)
        r={}
        for nm,P in (("X",X),("Y",Y),("Z",Z)):
            r[nm]=round(abs(np.linalg.eigvalsh(Q.conj().T@tavg(P)@Q)).max(),3)
        res.append((sgn,Q.shape[1],r))
    print(L,res,flush=True)
