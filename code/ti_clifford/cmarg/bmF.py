exec(open("idembase.py").read())
exec(open("idfast.py").read())
import random
GF2=galois.GF(2); random.seed(4)
for t in range(10):
    dA=random.randint(3,7); Az=sorted({0,dA}|{i for i in range(1,dA) if random.random()<0.5})
    T0,T1,lam,n=build([2*i for i in Az]); d=dA
    c=[0]*(2*d+3)
    for e in Az: c[2*e+2]^=1
    c[3]^=1;c[0]^=1
    P=galois.Poly(c[::-1],field=GF2)
    try: fs,_=P.factors()
    except Exception: continue
    T0m=np.array(T0,dtype=np.int64);T1m=np.array(T1,dtype=np.int64)
    vs=[]
    for Fp in fs:
        q=((P//Fp)*Fp.derivative()).coefficients(order='asc'); v=np.zeros(2*n,dtype=np.int64)
        for i,cf in enumerate(q):
            if cf: v[n+i-1+2]^=1
        vs.append(v)
    seqs=[[] for _ in fs]; M=np.eye(2*n,dtype=np.int64)
    for N in range(1,70):
        M=T0m@M%2; E=np.array(idpow_fast(GF2(T1m@M%2),8000),dtype=np.int64)
        for s,v in zip(seqs,vs): s.append(int((E@v)[2]%2))
    print(Az,"P=",P)
    for Fp,s in zip(fs,seqs):
        try: mp=galois.berlekamp_massey(GF2(s[20:]))
        except Exception as ex: mp=ex
        print("   F=",Fp," min poly of beta_N(F):",mp, " factors:", mp.factors() if hasattr(mp,'factors') and mp.degree>0 else '')
