import galois,numpy as np,sys
k=int(sys.argv[1]); F=galois.GF(2**k); M=2**k-1; X=F(np.arange(1,2**k))
reps=[];seen=set()
for d in range(1,M):
    if d in seen: continue
    cc={(d*2**l)%M for l in range(k)}; seen|=cc; reps.append((min(cc),len(cc)))
mu={d:min(((M-d)*2**l)%M for l in range(k)) for d,_ in reps}; size=dict(reps)
def tr(v,m):
    s=v.copy();t=v.copy()
    for _ in range(m-1): t=t**2; s=s+t
    return np.array(s,dtype=np.int64)
cands=sorted({3+mu[d] for d,_ in reps if bin(d).count('1')==4})
for n in cands:
    S=[d for d,_ in reps if d!=1 and mu[d]>=n-3]; r=len(S)
    if r>20 or r==0: continue
    G=np.array([tr(X**d,size[d]) for d in S],dtype=np.int64)
    ism=np.array([1 if mu[d]==n-3 else 0 for d in S])
    hits=0
    for start in range(0,1<<r,1<<16):
        ids=np.arange(start,min(start+(1<<16),1<<r))
        C=((ids[:,None]>>np.arange(r))&1)
        W=((C@G)%2).sum(1)
        ok=(W==n)&((C@ism)%2==1)
        if ok.any(): hits+=int(ok.sum())
    print("k",k,"n",n,"|S|",r,"solutions",hits,flush=True)
