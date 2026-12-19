import galois,sys
GF=galois.GF(2)
for Aexp in [[0,2,8],[0,2,10],[0,2,8,12]]:
    d=max(Aexp)//2
    # y^2*tau = y^2 A(y^2) + y^3 + 1
    c=[0]*(2*d+4)
    for e in Aexp: c[e+2]^=1
    c[3]^=1; c[0]^=1
    p=galois.Poly(c[::-1],field=GF)
    f,m=p.factors()
    print(Aexp,"deg",p.degree,"factors",[(q.degree,mm) for q,mm in zip(f,m)])
