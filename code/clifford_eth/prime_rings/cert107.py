exec(open('fam.py').read().split("def smallmult")[0])
from sympy import factorint
n=107
f=[p for p in galois.Poly([1]+[0]*(n-1)+[1],field=GF2).factors()[0] if p.degree>1][0]; d=f.degree; q0=2**(d//2)
K=galois.GF(2**d,irreducible_poly=f); eta=K(2)
ev=lambda S: sum((eta**(e%n) for e in S),K(0))
g=K([[ev(M[i][j]) for j in range(4)] for i in range(4)])
fs,ms=g.characteristic_poly().factors()
x=galois.Poly([1,0],field=K); one=galois.Poly([1],field=K)
for p in fs:
    N=q0**p.degree+1; fac=factorint(N,limit=None); o=N
    for pr in fac:
        while o%pr==0 and pow(x,o//pr,p)==one: o//=pr
    print("K-deg",p.degree,"factors",fac,"multiplicity",N//o,flush=True)
