import numpy as np, sys
from commutant import ring_ops
from commutant_k import sector_basis, comm_null
from mt_norm import kron, I, X, Z
for L in [int(a) for a in sys.argv[1:]]:
    U0,Zt,T=ring_ops(L); N=2**L; idx=np.arange(N); b=(idx[:,None]>>(L-1-np.arange(L)))&1
    c=np.array([sum(b[s,i]==1 and b[s,(i-1)%L]==0 for i in range(L)) for s in range(N)])   # number of down-clusters
    Pc=np.diag((-1.0)**c); Cnt=np.diag(c.astype(float))
    SX=sum(kron([X if i==j else I for i in range(L)]) for j in range(L))
    out=[]
    for name,mats in (("U0,Zt",[U0,Zt]),("SU2,(-1)^c",[SX,Zt,Pc]),("SU2,c",[SX,Zt,Cnt])):
        tot=0
        for V in sector_basis(T,L,N):
            n=V.shape[1]; tot+=comm_null([V.conj().T@M@V for M in mats],n).shape[1]
        out.append(f"{name}: {tot}")
    print(f"L={L}: commutant dims  "+"   ".join(out),flush=True)
