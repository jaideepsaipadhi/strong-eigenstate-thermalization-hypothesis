exec(open("idembase.py").read())
exec(open("idfast.py").read())
GF2=galois.GF(2)
for Az in [[0,2,3,5,6,7,8],[0,4,6,8,10,12,14,16] if False else None,[0,6,8,9,12,19,21,24,26,30,32]]:
    if Az is None: continue
    Aexp=[2*i for i in Az]; T0,T1,lam,n=build(Aexp); d=max(Az)
    c=[0]*(2*d+3)
    for e in Az: c[2*e+2]^=1
    c[3]^=1;c[0]^=1
    P=galois.Poly(c[::-1],field=GF2); Fp=galois.Poly([1,1,1],field=GF2)
    assert P%Fp==0
    q=((P//Fp)*Fp.derivative()).coefficients(order='asc')
    v=np.zeros(2*n,dtype=np.int64)
    for i,cf in enumerate(q):
        if cf: v[n+i-1+2]^=1
    T0m=np.array(T0,dtype=np.int64); T1m=np.array(T1,dtype=np.int64); M=np.eye(2*n,dtype=np.int64); s=''
    for N in range(1,13):
        M=(T0m@M)%2; E=np.array(idpow_fast(GF2((T1m@M)%2),20000),dtype=np.int64); s+=str(int((E@v)[2]%2))
    print(Az,"h_quad readout N=1..12:",s)
