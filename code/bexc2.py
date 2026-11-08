import numpy as np, scipy.linalg as sla, sys
from scipy.sparse.linalg import LinearOperator, eigsh
from commutant import ring_ops
from commutant_k import sector_basis
from mt_norm import kron, I, X, Z
def local_dist(psi,L,l):
    T=psi.reshape([2]*L); r=np.tensordot(T,T.conj(),axes=(list(range(l,L)),list(range(l,L)))).reshape(2**l,2**l)
    return 0.5*np.abs(np.linalg.eigvalsh(r-np.eye(2**l)/2**l)).sum()
for L in [int(a) for a in sys.argv[1:]]:
    U0,Zt,T=ring_ops(L); N=2**L
    op=lambda d: kron([{k%L:v for k,v in d.items()}.get(i,I) for i in range(L)])
    SX=sum(op({j:X}) for j in range(L)); SZZ=sum(op({j:Z,j+1:Z}) for j in range(L))
    secs=sector_basis(T,L,N)
    for k in sorted({0,L//2}):
        V=secs[k]; n=V.shape[1]; As=[V.conj().T@M@V for M in (SX,Zt,SZZ)]
        def mv(x):
            Xm=x.reshape(n,n); out=np.zeros_like(Xm)
            for A in As: C=A@Xm-Xm@A; out+=A@C-C@A
            return out.ravel()
        G=LinearOperator((n*n,n*n),matvec=mv,dtype=complex)
        w,v=eigsh(G,k=8,which='SA',tol=1e-10)
        null=v[:,w<1e-8]; d=null.shape[1]
        c=np.random.default_rng(2).normal(size=d); E=(null@c).reshape(n,n); E=(E+E.conj().T)/2
        ew,ev=sla.eigh(E); groups=[]
        for i,x in enumerate(ew):
            if groups and abs(x-groups[-1][0])<1e-6: groups[-1][1].append(i)
            else: groups.append([x,[i]])
        sizes=[len(g[1]) for g in groups]
        print(f"L={L} k={k}: sector dim {n}, B' dim {d}, block sizes {sizes}",flush=True)
        for x,ids in groups:
            if len(ids)<=4:
                for i in ids:
                    psi=V@ev[:,i]; psi/=np.linalg.norm(psi)
                    print(f"    small-block state: dist of 1/2/3-site marginals from max-mixed {local_dist(psi,L,1):.3f} {local_dist(psi,L,2):.3f} {local_dist(psi,L,3):.3f}",flush=True)
