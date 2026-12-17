import sys,galois,numpy as np
sys.argv=['x']
exec(open('b0.py').read().split("for f,e in")[0])
M=loadM('/tmp/l101z.txt')
for L in [11,13,19]:
    # Phi_L irreducible when 2 primitive mod L
    irr=galois.Poly([1]*L,field=galois.GF(2))
    if not irr.is_irreducible(): print(L,"Phi not irreducible");continue
    F=galois.GF(2**(L-1),irreducible_poly=irr)
    y=F(2)  # class of y
    def ev(p):
        x,s=p;val=F(0);i=0
        while x:
            if x&1: val+= y**((i-s)%L)
            x>>=1;i+=1
        return val
    A=F([[ev(M[i][j]) for j in range(4)] for i in range(4)])
    # char poly over F
    cp=galois.Poly(np.poly1d([1]).coeffs if False else [1],field=F)
    # compute char poly via Faddeev not valid in char 2; use det of (tI - A) with poly entries: use sympy-free approach: eigen via characteristic_poly
    cpol=A.characteristic_poly()
    facs=cpol.factors()
    print("L",L,"charpoly factors degrees:",[ (f.degree,m) for f,m in zip(*facs)])
    q=2**(L-1)
    for f,m in zip(*facs):
        d=f.degree
        E=galois.GF(2**((L-1)*d))
        # order of a root = order of x in F[x]/f : compute via multiplicative order of companion? use: order divides q^d-1
        N=q**d-1
        from sympy import factorint
        fa=factorint(N);o=N
        # x^o mod f == 1 ?
        X=galois.Poly([1,0],field=F)
        def powmod(e): return pow(X,e,f)
        for p_,k in fa.items():
            for _ in range(k):
                if powmod(o//p_)==galois.Poly([1],field=F): o//=p_
                else: break
        print(f"   factor deg {d}: root order = {o}  (q^{d}-1 = {N}),  log_q(order) = {np.log(o)/np.log(q):.3f}")
