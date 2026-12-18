import galois,numpy as np,itertools,sys
for k in (7,8,9,10):
    F=galois.GF(2**k); M=2**k-1; X=F(np.arange(1,2**k))
    reps=[];seen=set()
    for d in range(1,M):
        if d in seen: continue
        cc={(d*2**l)%M for l in range(k)}; seen|=cc; reps.append((min(cc),len(cc)))
    def tr(v):
        s=v.copy();t=v.copy()
        for _ in range(k-1): t=t**2; s=s+t
        return np.array(s,dtype=np.uint8)
    low=[(d,s) for d,s in reps if bin(d).count('1')<=4 and d!=1 and s==k]
    TR={d:tr(X**d) for d,_ in low}
    mu={d:min(((M-d)*2**l)%M for l in range(k)) for d,_ in low}
    found=[]
    for r in (1,2,3,4,5):
        for D in itertools.combinations([d for d,_ in low],r):
            f=np.zeros(M,dtype=np.uint8)
            for d in D: f^=TR[d]
            w=int(f.sum()); mm=min(mu[d] for d in D)
            if sum(1 for d in D if mu[d]==mm)%2==0: continue
            if w==3+mm and w%2==0:
                found.append((D,w)); continue
                T=X[f==1]
                ok=all(int(np.sum(T**j))==0 for j in range(1,w-3,2)) and int(np.sum(T**(w-3)))==1 and int(np.sum(T**(M-1)))==0
                if ok: found.append((D,w))
        if found: break
    print("k",k,"#low exps",len(low),"split members from low-degree trace sums:",found[:5],flush=True)
