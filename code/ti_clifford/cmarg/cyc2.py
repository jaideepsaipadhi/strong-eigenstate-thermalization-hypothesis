import galois,numpy as np
GF=galois.GF(2)
def run(Aexp):
    d=max(Aexp)//2; lo,hi=-2,2*d; n=hi-lo+1; Ay={e//2 for e in Aexp}
    Lam=lambda v:{k//2 for k in v if k%2==0}
    def mul(a,b):
        r=set()
        for x in a:
            for y in b: r^={x+y}
        return r
    K=lambda v: mul(Ay^{-1},Lam(v))^Lam(mul({1},v))
    # matrix of K on W basis y^lo..y^hi (columns)
    M=np.zeros((n,n),dtype=int)
    for i in range(n):
        for e in K({lo+i}): M[e-lo,i]=1
    Mg=GF(M); a0=GF([1 if lo+i==0 else 0 for i in range(n)])
    rows=[];f=a0
    for c in range(4*n): rows.append(f); f=f@Mg
    rk=np.linalg.matrix_rank(GF(np.array(rows)))
    print(Aexp,"dim W",n,"K-cyclic span of a0 on W:",rk,"deficiency",n-rk)
for A in ([0,2,8],[0,2,10],[0,2,8,12],[0,4,6],[0,2,4],[0,2,6]): run(A)
