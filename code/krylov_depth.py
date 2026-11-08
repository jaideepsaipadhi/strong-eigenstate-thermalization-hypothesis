# Cyclicity of seed e_K (standard-rep vector, V_1^K) under alg(E_j, Q) on middle layer, K!=0.
# Report span dimension of words of Q-depth d: E_{j_d} Q ... E_{j_1} Q e_K.
import numpy as np, itertools, sys
def block(L,K):
    k=(L-1)//2
    def canon(s):
        best=None
        for m in range(L):
            r=tuple(sorted((x+m)%L for x in s))
            if best is None or r<best: best,sh=r,m
        return best,sh
    reps=sorted({canon(s)[0] for s in itertools.combinations(range(L),k)}); idx={r:i for i,r in enumerate(reps)}; n=len(reps)
    w=np.exp(2j*np.pi*K/L); A=np.zeros((n,n),complex); seed=np.zeros(n,complex)
    for i,r in enumerate(reps):
        ss=set(r); seed[i]=sum(w**x for x in r)
        for x in r:
            for y in range(L):
                if y not in ss:
                    c,sh=canon(tuple((ss-{x})|{y})); A[idx[c],i]+=w**(-sh)
    Q=np.array([(-1.0)**sum(1 for x in r if (x-1)%L not in set(r)) for r in reps])
    e,V=np.linalg.eigh((A+A.conj().T)/2); ev=np.unique(np.round(e,6))
    P=[V[:,np.abs(e-x)<1e-5] for x in ev]
    return n,Q,P,seed/np.linalg.norm(seed)
for L in map(int,sys.argv[1:]):
    n,Q,P,s=block(L,1); vecs=[s]; basis=np.array([s]).T
    out=[]
    for d in range(1,6):
        new=[Pj@(Pj.conj().T@(Q*v)) for v in vecs for Pj in P]
        new=[v for v in new if np.linalg.norm(v)>1e-10]
        basis=np.linalg.qr(np.column_stack([basis]+new))[0]; r=np.linalg.matrix_rank(np.column_stack([basis]),1e-8)
        # keep independent new vectors only
        M=np.column_stack(new); U,S,_=np.linalg.svd(M,full_matrices=False); vecs=list(U[:,S>1e-8*S[0]].T)
        out.append(r)
        if r==n: break
    print(f"L={L} block dim {n}, #isotypic {len(P)}, cumulative rank by depth: {out}")
