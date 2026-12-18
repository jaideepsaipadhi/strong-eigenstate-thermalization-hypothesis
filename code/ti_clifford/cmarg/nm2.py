exec(open("idembase.py").read())
exec(open("idfast.py").read())
import random
GF2=galois.GF(2); random.seed(4)
mems=[[0,2,3,5,6,7,8]]+[None]*12
for t in range(13):
    if mems[t] is None:
        dA=random.randint(3,8); Az=sorted({0,dA}|{i for i in range(1,dA) if random.random()<0.5})
    else: Az=mems[t]
    T0,T1,lam,n=build([2*i for i in Az]); d=max(Az)
    c=[0]*(2*d+3)
    for e in Az: c[2*e+2]^=1
    c[3]^=1;c[0]^=1
    P=galois.Poly(c[::-1],field=GF2)
    try: fs,_=P.factors()
    except Exception: continue
    T0m=np.array(T0,dtype=np.int64);T1m=np.array(T1,dtype=np.int64)
    K=GF2(T1m[:n,:n]); R=1; M=K.copy()
    while not (M==GF2.Identity(n)).all(): M=M@K; R+=1
    N=2*R*((3*n)//(2*R)+2)-1
    TN=np.array(np.linalg.matrix_power(GF2(T0m),N),dtype=np.int64)
    E=np.array(idpow_fast(GF2(T1m@TN%2),20000),dtype=np.int64)
    out=[]
    for Fp in fs:
        q=((P//Fp)*Fp.derivative()).coefficients(order='asc'); v=np.zeros(2*n,dtype=np.int64)
        for i,cf in enumerate(q):
            if cf: v[n+i-1+2]^=1
        F1=int(Fp.coefficients(order='asc')[1]) if Fp.degree>=1 else 0
        out.append((int(Fp.degree),F1,int((E@v)[2]%2)))
    tv=np.zeros(2*n,dtype=np.int64)
    tv[n+0]=1
    for i in Az: tv[n+2*i+2]^=1
    print(Az,"R=",R," (deg,F1,readout):",out," tau+y:",int((E@tv)[2]%2))
