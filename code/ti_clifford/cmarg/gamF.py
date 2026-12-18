exec(open("idembase.py").read())
exec(open("idfast.py").read())
import random
GF2=galois.GF(2); random.seed(4)
for t in range(8):
    dA=random.randint(3,8); Az=sorted({0,dA}|{i for i in range(1,dA) if random.random()<0.5})
    T0,T1,lam,n=build([2*i for i in Az]); d=dA
    c=[0]*(2*d+3)
    for e in Az: c[2*e+2]^=1
    c[3]^=1;c[0]^=1
    P=galois.Poly(c[::-1],field=GF2)
    try: fs,_=P.factors()
    except Exception: continue
    E1=np.array(idpow_fast(T1,8000),dtype=np.int64); G=E1[:n,n:]
    for Fp in fs:
        q=((P//Fp)*Fp.derivative()).coefficients(order='asc'); h=np.zeros(n,dtype=np.int64)
        for i,cf in enumerate(q):
            if cf: h[i-1+2]^=1
        g=G@h%2
        print(Az,"F=",Fp,"  supp h_F:",[i-2 for i in range(n) if h[i]]," supp Gamma h_F:",[i-2 for i in range(n) if g[i]])
