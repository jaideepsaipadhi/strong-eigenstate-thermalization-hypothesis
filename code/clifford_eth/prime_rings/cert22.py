exec(open('fam2.py').read().split("nlist=")[0])
from sympy import factorint, divisors, cyclotomic_poly
import sympy
def fact2(e):  # factor 2^e-1 via cyclotomic pieces
    out={}
    for k in divisors(e):
        val=int(sympy.cyclotomic_poly(k,2))
        for p,m in factorint(val).items(): out[p]=out.get(p,0)+m
    return out
for n in [67,83,131]:
    f=[p for p in galois.Poly([1]+[0]*(n-1)+[1],field=GF2).factors()[0] if p.degree>1][0]; d=f.degree
    K=galois.GF(2**d,irreducible_poly=f); eta=K(2)
    ev=lambda S: sum((eta**(e%n) for e in S),K(0))
    g=K([[ev(M[i][j]) for j in range(4)] for i in range(4)])
    fs,ms=g.characteristic_poly().factors(); N=2**(2*d)-1
    try:
        fac=fact2(2*d)
    except Exception as ex: print(n,"factor fail",ex); continue
    x=galois.Poly([1,0],field=K); one=galois.Poly([1],field=K)
    for p in fs:
        o=N
        for pr in fac:
            while o%pr==0 and pow(x,o//pr,p)==one: o//=pr
        print(f"n={n} exact orbit multiplicity {N//o}",flush=True)
