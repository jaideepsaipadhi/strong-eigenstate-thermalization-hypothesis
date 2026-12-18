import galois,numpy as np,sys
for k,fn in ((8,'k8A.txt'),(9,'k9A.txt')):
    F=galois.GF(2**k);M=2**k-1;X=F(np.arange(1,2**k));GF2=galois.GF(2)
    A=eval(open(fn).read()); c=[0]*(max(A)+5)
    for e in A: c[e+2]^=1
    c[3]^=1;c[0]^=1
    P=galois.Poly(c[::-1],field=F); T=set(int(r) for r in P.roots())
    ind=np.array([1 if int(x) in T else 0 for x in X])
    def tr(v,m):
        s=v.copy();t=v.copy()
        for _ in range(m-1): t=t**2; s=s+t
        return np.array(s,dtype=int)
    reps=[];seen=set()
    for d in range(1,M):
        if d in seen: continue
        cc={(d*2**l)%M for l in range(k)}; seen|=cc; reps.append((min(cc),len(cc)))
    B=np.array([tr(X**d,s) for d,s in reps]).T   # trace from subfield F_{2^s} for short cosets
    aug=np.hstack([GF2(B),GF2(ind).reshape(-1,1)]); R=np.array(aug.row_reduce()); nc=B.shape[1]
    D=[]
    for i in range(R.shape[0]):
        nz=np.nonzero(R[i,:nc])[0]
        if len(nz) and R[i,nc]: D.append(reps[nz[0]][0])
    mu={d:min(((M-d)*2**l)%M for l in range(k)) for d in D}
    print("k",k,"n",len(T),"|D|",len(D)); print("  D:",sorted(D)); print("  binwt:",[bin(d).count('1') for d in sorted(D)]); print("  mu_min",min(mu.values()),"argmin",[d for d in D if mu[d]==min(mu.values())])
