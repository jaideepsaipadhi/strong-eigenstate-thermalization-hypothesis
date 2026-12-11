exec(open('fam.py').read().split("for n in [29")[0])
from sympy import factorint
for n in [59,61]:
    f=[p for p in galois.Poly([1]+[0]*(n-1)+[1],field=GF2).factors()[0] if p.degree>1][0]; d=f.degree; q0=2**(d//2)
    K=galois.GF(2**d,irreducible_poly=f); eta=K(2)
    ev=lambda S: sum((eta**(e%n) for e in S),K(0))
    g=K([[ev(M[i][j]) for j in range(4)] for i in range(4)])
    fs,ms=g.characteristic_poly().factors()
    x=galois.Poly([1,0],field=K); one=galois.Poly([1],field=K)
    for p in fs:
        kk=p.degree; N=q0**kk+1; fac=factorint(N)
        o=N
        for pr,e in fac.items():
            while o%pr==0 and pow(x,o//pr,p)==one: o//=pr
        print(f"n={n} piece K-deg {kk}: N=q0^{kk}+1 factors {fac}; exact order o=N/{N//o}",flush=True)
