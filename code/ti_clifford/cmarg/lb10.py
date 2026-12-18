import galois,numpy as np,itertools,sys
k=int(sys.argv[1]); F=galois.GF(2**k); M=2**k-1; X=F(np.arange(1,2**k)); GF2=galois.GF(2)
reps=[];seen=set()
for d in range(1,M):
    if d in seen: continue
    cc={(d*2**l)%M for l in range(k)}; seen|=cc; reps.append((min(cc),len(cc)))
mu={d:min(((M-d)*2**l)%M for l in range(k)) for d,_ in reps}
def tr(v,m):
    s=v.copy();t=v.copy()
    for _ in range(m-1): t=t**2; s=s+t
    return np.array(s,dtype=np.uint8)
size=dict(reps)
rng=np.random.default_rng(0)
cands=sorted({3+mu[d] for d,_ in reps if bin(d).count('1')==4 and 0.12*2**k<3+mu[d]<0.3*2**k})
print("k",k,"candidate n:",cands,flush=True)
for n in cands:
    S=[d for d,_ in reps if d!=1 and mu[d]>=n-3]
    dmin=[d for d in S if mu[d]==n-3]
    G=np.array([tr(X**d,size[d]) for d in S],dtype=np.uint8)   # rows
    r=len(S); hit=None
    for it in range(400):
        perm=rng.permutation(M); Gp=GF2(G[:,perm]); 
        R=np.array(Gp.row_reduce())   # systematic-ish
        # map rows back to D-combinations: track via augmenting identity
        Aug=GF2(np.hstack([G[:,perm],np.eye(r,dtype=np.uint8)])); RR=np.array(Aug.row_reduce())
        rows=RR[:, :M]; comb=RR[:, M:]
        for p in (1,2):
            for idx in itertools.combinations(range(r),p):
                cw=rows[list(idx)].sum(0)%2; w=int(cw.sum())
                if w!=n: continue
                c=comb[list(idx)].sum(0)%2
                D=[S[i] for i in range(r) if c[i]]
                if sum(1 for d in D if mu[d]==n-3)%2==1: hit=D;break
            if hit: break
        if hit: break
    print(" n",n,"|S|",r,"hit",hit,flush=True)
