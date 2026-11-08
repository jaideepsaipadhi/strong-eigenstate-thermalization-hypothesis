import numpy as np, sys
from commutant import ring_ops
from commutant_k import sector_basis, comm_null
from mt_norm import kron, I, X, Z
for L in [int(a) for a in sys.argv[1:]]:
    U0,Zt,T=ring_ops(L); N=2**L
    op=lambda d: kron([d.get(i%L,I) for i in range(L)]) if False else kron([ {k%L:v for k,v in d.items()}.get(i,I) for i in range(L)])
    SX=sum(op({j:X}) for j in range(L)); SZZ=sum(op({j:Z,j+1:Z}) for j in range(L))
    secs=sector_basis(T,L,N); da=db=0; inA=[];inB=[]
    for k,V in enumerate(secs):
        n=V.shape[1]; r=lambda M: V.conj().T@M@V
        CA=comm_null([r(U0),r(Zt)],n); CB=comm_null([r(SX),r(Zt),r(SZZ)],n)
        da+=CA.shape[1]; db+=CB.shape[1]
        # double-commutant tests: is SX (resp. U0) in the other algebra?
        def in_alg(M,C): return max((np.linalg.norm(r(M)@c.reshape(n,n)-c.reshape(n,n)@r(M)) for c in C.T),default=0)<1e-8
        inA.append(in_alg(SX,CA) and in_alg(SZZ,CA)); inB.append(in_alg(U0,CB))
    print(f"L={L}: dim A'={da}  dim B'={db}  | SX,SZZ in A per sector: {inA}  | U0 in B per sector: {inB}",flush=True)
