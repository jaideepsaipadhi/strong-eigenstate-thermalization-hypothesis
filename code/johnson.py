# Lemma B via the faithful middle layer: is C = alg(A1, Q, T) irreducible on each (K[,parity]) block?
import numpy as np, itertools, sys, time
def run(L,a=0.6180339887,b=0.4142135624):
    k=(L-1)//2; t0=time.time()
    def canon(s):
        best=None
        for m in range(L):
            r=tuple(sorted((x+m)%L for x in s))
            if best is None or r<best: best=r; sh=m
        return best,sh           # canon = T^sh s
    reps=sorted({canon(s)[0] for s in itertools.combinations(range(L),k)}); idx={r:i for i,r in enumerate(reps)}; n=len(reps)
    def ncl(s):
        ss=set(s); return sum(1 for x in s if (x-1)%L not in ss)
    Qd=np.array([(-1.0)**ncl(r) for r in reps])
    # A1 neighbours of each rep with shifts
    nb=[]
    for r in reps:
        ss=set(r); lst=[]
        for x in r:
            for y in range(L):
                if y not in ss:
                    c,sh=canon(tuple((ss-{x})|{y})); lst.append((idx[c],sh))
        nb.append(lst)
    rref=[canon(tuple((-x)%L for x in r)) for r in reps]
    bad=[]
    for K in range(L):
        w=np.exp(2j*np.pi*K/L)
        A=np.zeros((n,n),complex)
        for i,lst in enumerate(nb):
            for j,sh in lst: A[j,i]+=w**(-sh)
        Q=np.diag(Qd).astype(complex)
        subs=[np.eye(n)]
        if K==0:
            R=np.zeros((n,n))
            for i,(c,sh) in enumerate(rref): R[idx[c],i]=1
            ev,V=np.linalg.eigh((R+R.T)/2); subs=[V[:,ev>0],V[:,ev<0]]
        specs=[]
        for W in subs:
            if W.shape[1]==0: continue
            Ab=W.conj().T@A@W; Qb=W.conj().T@Q@W
            H=Ab+a*Qb+b*(Qb@Ab@Qb)
            e,U=np.linalg.eigh((H+H.conj().T)/2); specs.append(np.round(e,8))
            gap=np.min(np.diff(e)) if len(e)>1 else 1.0
            adj=(np.abs(U.conj().T@Qb@U)>1e-9)|(np.abs(U.conj().T@Ab@U)>1e-9)
            m=len(e); seen=np.zeros(m,bool); comp=0
            for i0 in range(m):
                if not seen[i0]:
                    comp+=1; st=[i0]; seen[i0]=True
                    while st:
                        x=st.pop()
                        for y in np.where(adj[x]&~seen)[0]: seen[y]=True; st.append(y)
            if gap<1e-9 or comp>1: bad.append((K,W.shape[1],float(gap),comp))
        if K==0 and len(specs)==2 and len(specs[0])==len(specs[1]) and np.allclose(specs[0],specs[1]): bad.append(("K0 parity blocks equivalent?",))
    print(f"L={L} (layer k={k}, {n} orbits/block): "+("IRREDUCIBLE on every block" if not bad else str(bad))+f"  [{time.time()-t0:.1f}s]",flush=True)
for L in [int(x) for x in sys.argv[1:]]: run(L)
