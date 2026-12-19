import galois,itertools,numpy as np
k=7; F=galois.GF(2**k); GF2=galois.GF(2)
R=galois.Poly([1]+[0]*(2**k-2)+[1],field=GF2); fs=list(R.factors()[0])
for r in range(len(fs),0,-1):
  for sub in itertools.combinations(range(len(fs)),r):
    P=galois.Poly([1],field=GF2)
    for i in sub: P*=fs[i]
    c=P.coefficients(order='asc')
    if [i for i in range(1,len(c),2) if c[i]]==[3] and P.degree>=20:
        PF=galois.Poly(P.coefficients(),field=F); T=[int(x) for x in PF.roots()]
        print("deg",P.degree,"|T|",len(T))
        vecs=np.array([[ (t>>b)&1 for b in range(k)] for t in T])
        print(" F2-rank of T:",np.linalg.matrix_rank(GF2(vecs)))
        S=set(T); sums=set(a^b for a in T for b in T if a!=b)
        print(" |T+T| =",len(sums),"; T∪{0} closed under +?", all((a^b) in S|{0} for a in T for b in T))
        # affine dims: check sets x+T
        best=0
        for x in range(1,2**k):
            Sx=set(t^x for t in T)
            # count largest subspace contained: test span closure size
        tx=[t^T[0] for t in T]
        print(" rank of T - t0:",np.linalg.matrix_rank(GF2(np.array([[ (t>>b)&1 for b in range(k)] for t in tx]))))
        raise SystemExit
