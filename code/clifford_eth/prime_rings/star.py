import galois,pickle,sympy,numpy as np
from sympy import factorint
M=pickle.load(open('M.pkl','rb'))
GF2=galois.GF(2)
for n in [7,23,31,47,71,79,103]:
    facs=galois.Poly([1]+[0]*(n-1)+[1],field=GF2).factors()[0]
    seen=set()
    for f in facs:
        if f.degree<=1: continue
        rev=galois.Poly(f.coeffs[::-1],field=GF2)
        if rev==f or str(f) in seen: continue
        seen.add(str(rev)); d=f.degree
        K=galois.GF(2**d,irreducible_poly=f)
        eta=K.primitive_element if False else K(2)  # class of y
        def ev(S): 
            r=K(0)
            for e in S: r+=eta**(e%n)
            return r
        g=K([[ev(M[i][j]) for j in range(4)] for i in range(4)])
        chi=g.characteristic_poly()
        rec=galois.Poly(chi.coeffs[::-1],field=K)
        star = galois.gcd(chi,rec).degree==0
        o=None; ords=[]
        for p,mult in zip(*chi.factors()):
            k=p.degree; N=2**(d*k)-1; x=galois.Poly([1,0],field=K)
            for r in factorint(N):
                while N%r==0 and pow(x,N//r,p)==galois.Poly([1],field=K): N//=r
            ords.append((k,mult,N))
        omin=min(o for _,_,o in ords)
        print(f"n={n} d={d} star={star} factors(deg,mult,ord)={ords}  log2(o_min)={np.log2(omin):.1f} vs log2 sqrt|F|={2*d}")
