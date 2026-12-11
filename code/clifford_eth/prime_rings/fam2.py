exec(open('fam.py').read().split("def smallmult")[0])
import sys,time
from sympy import primerange, n_order
def mult_small(p,K,N,B=20000):
    x=galois.Poly([1,0],field=K); one=galois.Poly([1],field=K)
    assert pow(x,N,p)==one
    m=1
    for r in primerange(3,B):
        while N%(m*r)==0 and pow(x,N//(m*r),p)==one: m*=r
    return m
nlist=[n for n in primerange(5,140) if n_order(2,n)==n-1]
for n in nlist:
    t0=time.time()
    f=[p for p in galois.Poly([1]+[0]*(n-1)+[1],field=GF2).factors()[0] if p.degree>1][0]; d=f.degree; q0=2**(d//2)
    K=galois.GF(2**d,irreducible_poly=f); eta=K(2)
    ev=lambda S: sum((eta**(e%n) for e in S),K(0))
    g=K([[ev(M[i][j]) for j in range(4)] for i in range(4)])
    fs,ms=g.characteristic_poly().factors(); degs=sorted(p.degree for p in fs)
    line=f"n={n} pattern={degs}"
    if degs==[1,3]:
        ms_=[(p.degree,mult_small(p,K,q0**p.degree+1)) for p in fs]
        p3=[p for p in fs if p.degree==3][0]
        R=K(np.zeros((4,4),int)); P=K(np.eye(4,dtype=int))
        for c in p3.coeffs[::-1]: R=R+c*P; P=P@g
        ker={}
        for s in [6,12,(n-1)//4,(n-1)//2]:
            cols=[]
            for comp in range(4):
                for e in range(s):
                    v=K([0,0,0,0]); v[comp]=eta**e; w=R@v
                    cols.append(np.concatenate([np.array(w[i].vector()) for i in range(4)]))
            ker[s]=4*s-np.linalg.matrix_rank(GF2(np.array(cols).T))
        line+=f" mult(no factor<2e4)={ms_} ker={ker}"
    print(line, f"[{time.time()-t0:.0f}s]",flush=True)
