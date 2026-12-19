import itertools,numpy as np,galois,sys
GF=galois.GF(2)
def mul(a,b):
    r=set()
    for x in a:
        for y in b: r^={x+y}
    return r
Lam=lambda v:{k//2 for k in v if k%2==0}
def run(Aexp,W):
    d=max(Aexp)//2; lo,hi=-2,2*d; n=hi-lo+1
    a=set(Aexp); b={1,-2}; tau=a^b; ab1=mul(a,b)^{0}
    T0=lambda f,g:(Lam(f),Lam(f^mul(tau,g)))
    T1=lambda f,g:(Lam(mul(tau,f)^g),Lam(g))
    bar=lambda v:{-k for k in v}
    vecs=[]
    supp=range(W)
    for m1 in range(1<<W):
        v1={i for i in supp if m1>>i&1}
        for m2 in range(1<<W):
            v2={i for i in supp if m2>>i&1}
            if not v1 and not v2: continue
            c1=mul(bar(v1),v2)^mul(bar(v2),v1)
            c0=mul(bar(v1),v1^mul(a,v2))^mul(bar(v2),mul(b,v1)^mul(ab1,v2))
            for w in ((0,)*12,(1,)*12):
                f,g=c1,c0
                for x in w: f,g=(T1 if x else T0)(f,g)
                assert all(lo<=e<=hi for e in f|g),(f,g)
                vecs.append([1 if lo+i in f else 0 for i in range(n)]+[1 if lo+i in g else 0 for i in range(n)])
    print(Aexp,"W",W,"span of pushed string states",np.linalg.matrix_rank(GF(np.array(vecs))),"of",2*n,flush=True)
for A in ([0,2,8],[0,2,8,14]):
    for W in (1,2,3,4): run(A,W)
