import galois,numpy as np,itertools,sys
def cosreps(k):
    M=2**k-1; seen=set(); reps=[]
    for d in range(1,M):
        if d in seen: continue
        c={(d*2**l)%M for l in range(k)}; seen|=c; reps.append(min(c))
    return reps
for k in range(5,10):
    F=galois.GF(2**k); X=F(np.arange(1,2**k)); M=2**k-1
    def tr(v):
        s=v.copy(); t=v.copy()
        for _ in range(k-1): t=t**2; s=s+t
        return np.array(s,dtype=int)
    reps=cosreps(k); trc={d:tr(X**d) for d in reps}
    hits=[]
    for d1,d2 in itertools.combinations(reps,2):
        for c1 in (0,1):
            for c2 in (0,1):
                mask=(trc[d1]==c1)&(trc[d2]==c2)
                n=int(mask.sum())
                if n<6 or n%2: continue
                T=X[mask]
                ok=True
                for j in range(1,n-3,2):
                    if int(np.sum(T**j))!=0: ok=False;break
                if not ok: continue
                if int(np.sum(T**(n-3)))!=1: continue
                if int(np.sum(T**(M-1)))!=0: continue
                hits.append((d1,d2,c1,c2,n))
    print("k",k,"two-trace split members:",hits[:6],"count",len(hits),flush=True)
