import numpy as np
from scipy.linalg import null_space
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
for L in (4,6,8,10):
    n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1
    cz=np.ones(n)
    for j in range(L): cz*=np.where(bits[:,j]&bits[:,(j+1)%L],-1,1)
    def tot(P):
        T=0
        for j in range(L):
            ops=[np.eye(2)]*L;ops[j]=P;M=ops[L-1]
            for q in range(L-2,-1,-1):M=np.kron(M,ops[q])
            T=T+M
        return T
    Sx,Sy,Sz=tot(X),tot(Y),tot(Z)
    S=null_space(np.vstack([Sx,Sy,Sz]))  # singlet sector (all total spin components zero) 
    out=[]
    for sgn in (1,-1):
        Pc=np.diag((cz==sgn).astype(float))
        # vectors in span(S) with CZ=sgn: S c with (1-Pc) S c = 0
        k=null_space((np.eye(n)-Pc)@S).shape[1]; out.append(k)
    print(L,"singlet dim",S.shape[1],"singlet∩CZ=+1",out[0],"singlet∩CZ=-1",out[1],"total",sum(out),flush=True)
