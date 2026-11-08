import numpy as np, sys
from generation import layer
from gen_top import down
def top(L,k):
    u,s,vh=np.linalg.svd(down(L,k)); return vh[(s>1e-9).sum():].T
def ddih(L):
    ks=list(range(3,L//2+1))
    def act(k,f):
        Sub,idx=layer(L,k); P=np.zeros((len(Sub),len(Sub)))
        for a,s in enumerate(Sub): P[idx[tuple(sorted(f(x) for x in s))],a]=1
        return P
    els=[lambda x,m=m:(x+m)%L for m in range(L)]+[lambda x,m=m:(-x+m)%L for m in range(L)]
    Ts={k:top(L,k) for k in [1,2]+ks}
    blocks={k:[Ts[k].T@act(k,f)@Ts[k] for f in els] for k in Ts}
    rows=[np.ones((1,len(els)))]
    for k in (1,2): rows.append(np.array([b.ravel() for b in blocks[k]]).T)
    for k in Ts:
        R=Ts[k].T@act(k,els[1])@Ts[k]; rows.append(np.array([(b@R-R@b).ravel() for b in blocks[k]]).T)
    M=np.vstack(rows); G=M.T@M; w,v=np.linalg.eigh(G); Cn=v[:,w<1e-9*w.max()]
    ops=np.vstack([np.array([b.ravel() for b in blocks[k]]).T for k in ks])@Cn
    return np.linalg.matrix_rank(ops,tol=1e-8) if ops.size else 0
if __name__=='__main__':
    for L in [int(a) for a in sys.argv[1:]]: print(f"L={L}: dihedral leftovers = {ddih(L)}",flush=True)
