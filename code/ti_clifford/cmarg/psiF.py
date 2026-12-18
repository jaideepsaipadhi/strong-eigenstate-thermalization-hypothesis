exec(open("idembase.py").read())
exec(open("idfast.py").read())
import random
GF2=galois.GF(2)
random.seed(4); rows=[]
for t in range(10):
    dA=random.randint(3,9); Az=sorted({0,dA}|{i for i in range(1,dA) if random.random()<0.5})
    Aexp=[2*i for i in Az]; T0,T1,lam,n=build(Aexp)
    e1=idpow_fast(T1,6000); G=e1[:n,n:]
    d=dA; c=[0]*(2*d+3)
    for e in Az: c[2*e+2]^=1
    c[3]^=1;c[0]^=1
    P=galois.Poly(c[::-1],field=GF2)
    try: fs,_=P.factors()
    except Exception: continue
    for Fp in fs:
        Q=(P//Fp)*Fp.derivative()   # (P/F)F'
        q=Q.coefficients(order='asc'); hF={i-1 for i,cf in enumerate(q) if cf}   # /y
        F1=int(Fp.coefficients(order='asc')[1]) if Fp.degree>=1 else 0
        vec=np.zeros(n,dtype=np.int64)
        ok=True
        for e in hF:
            if -2<=e<=2*d: vec[e+2]^=1
            else: ok=False
        if not ok: continue
        psi=int((G@vec)[2]%2)
        rows.append((dA,Fp.degree,F1,int(vec[2]),psi, int(Fp(1)) ))
print("(degA, degF, F1, a0(hF), psi=a0(Gamma hF), F(1)):")
for r in rows: print(r)
