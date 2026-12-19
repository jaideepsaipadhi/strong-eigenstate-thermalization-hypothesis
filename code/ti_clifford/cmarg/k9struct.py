import galois,numpy as np,itertools
k=9; F=galois.GF(2**k); GF2=galois.GF(2); M=2**k-1
A=eval(open('k9A.txt').read())
c=[0]*(max(A)+5); 
for e in A: c[e+2]^=1
c[3]^=1; c[0]^=1
P=galois.Poly(c[::-1],field=F); T=set(int(r) for r in P.roots()); print("|T|",len(T),"deg",P.degree)
X=F(np.arange(1,2**k)); ind=np.array([1 if int(x) in T else 0 for x in X])
def tr(v):
    s=v.copy();t=v.copy()
    for _ in range(k-1): t=t**2; s=s+t
    return np.array(s,dtype=int)
reps=[]; seen=set()
for d in range(1,M):
    if d in seen: continue
    cc={(d*2**l)%M for l in range(k)}; seen|=cc; reps.append(min(cc))
TR={d:tr(X**d) for d in reps}
for r in (1,2,3):
    hits=[]
    for ds in itertools.combinations(reps,r):
        for cs in itertools.product((0,1),repeat=r):
            m=np.ones(M,dtype=bool)
            for d,cv in zip(ds,cs): m&=(TR[d]==cv)
            if np.array_equal(m.astype(int),ind): hits.append((ds,cs))
    print("intersection of",r,"trace conditions:",hits[:5],flush=True)
    if hits: break
# Boolean degree via span test: is ind in span of {Tr(x^d)} (degree-1 traces)? 
B=np.array([TR[d] for d in reps]).T
print("ind in span of single traces:", np.linalg.matrix_rank(GF2(B))==np.linalg.matrix_rank(GF2(np.hstack([B,ind[:,None]]))))
