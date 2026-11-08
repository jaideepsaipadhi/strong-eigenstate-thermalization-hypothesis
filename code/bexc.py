import numpy as np, scipy.linalg as sla, sys
from commutant import ring_ops
from commutant_k import sector_basis, comm_null
from mt_norm import kron, I, X, Z
def ops(L):
    op=lambda d: kron([{k%L:v for k,v in d.items()}.get(i,I) for i in range(L)])
    return sum(op({j:X}) for j in range(L)), sum(op({j:Z,j+1:Z}) for j in range(L))
for L,k in [(8,0)]+[(int(a),int(b)) for a,b in zip(sys.argv[1::2],sys.argv[2::2])]:
    U0,Zt,T=ring_ops(L); N=2**L; SX,SZZ=ops(L); V=sector_basis(T,L,N)[k]; n=V.shape[1]; r=lambda M:V.conj().T@M@V
    C=comm_null([r(SX),r(Zt),r(SZZ)],n)
    c=np.random.default_rng(1).normal(size=C.shape[1]); E=(C@c).reshape(n,n); E=(E+E.conj().T)/2
    w,v=sla.eigh(E); vals=[]; 
    for x in w:
        if vals and abs(x-vals[-1][0])<1e-7: vals[-1][1]+=1
        else: vals.append([x,1])
    print(f"L={L} k={k}: B' dim {C.shape[1]}, invariant blocks {[m for _,m in vals]}")
    for val,m in vals:
        if m<=4:
            Wb=V@v[:,np.abs(w-val)<1e-7]
            for M,name in ((SX,'SX'),(Zt,'SZ'),(SZZ,'SZZ')):
                ev=np.linalg.eigvalsh(Wb.conj().T@M@Wb); print(f"   block dim {m}: {name} eigenvalues on block {np.round(ev,4)}")
            psi=Wb[:,0]; top=np.argsort(-np.abs(psi))[:8]
            print("   configs:",[(format(t,f'0{L}b'),round(abs(psi[t])**2,4)) for t in top])
            # is block an eigenspace of the total-spin-like / XXZ structure? check S^2 of total spin
            Sx,Sz=SX/2,Zt/2; Sy=sum(kron([{j:np.array([[0,-1j],[1j,0]])}.get(i,I) for i in range(L)]) for j in range(L))/2
            S2=Sx@Sx+Sy@Sy+Sz@Sz; print("   total-spin S^2 on block:",np.round(np.linalg.eigvalsh(Wb.conj().T@S2@Wb),4))
