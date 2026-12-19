exec(open("idembase.py").read())
exec(open("idfast.py").read())
import random
GF2=galois.GF(2)
random.seed(4)
for t in range(8):
    dA=random.randint(3,8); Az=sorted({0,dA}|{i for i in range(1,dA) if random.random()<0.5})
    Aexp=[2*i for i in Az]; T0,T1,lam,n=build(Aexp)
    d=dA; c=[0]*(2*d+3)
    for e in Az: c[2*e+2]^=1
    c[3]^=1;c[0]^=1
    P=galois.Poly(c[::-1],field=GF2)
    try: fs,_=P.factors()
    except Exception: continue
    T0m=np.array(T0,dtype=np.int64); T1m=np.array(T1,dtype=np.int64)
    Ts=[]; M=np.eye(2*n,dtype=np.int64)
    for N in range(1,25):
        M=(T0m@M)%2; Ts.append(idpow_fast(GF2((T1m@M)%2),6000))
    print(Az)
    for Fp in fs:
        q=((P//Fp)*Fp.derivative()).coefficients(order='asc')
        v=np.zeros(2*n,dtype=np.int64)
        for i,cf in enumerate(q):
            if cf: v[n+i-1+2]^=1
        row=''.join(str(int((np.array(E,dtype=np.int64)@v)[2]%2)) for E in Ts)
        print("  F deg",Fp.degree,"lam e_N Y(h_F), N=1..24:",row)
