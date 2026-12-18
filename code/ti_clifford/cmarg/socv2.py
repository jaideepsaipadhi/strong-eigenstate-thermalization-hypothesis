exec(open("idembase.py").read())
exec(open("idfast.py").read())
GF2=galois.GF(2)
for Az in [[0,2,3,5,6,7,8],[0,4,5,6,8,9,10,12,13,14,16]]:
    T0,T1,lam,n=build([2*i for i in Az]); d=max(Az)
    T1m=np.array(T1,dtype=np.int64); T0m=np.array(T0,dtype=np.int64)
    K=GF2(T1m[:n,:n]); I=GF2.Identity(n); y=GF2.Zeros(n); y[3]=1
    ns=np.hstack([K+I,y.reshape(-1,1)]).null_space(); g=[r[:-1] for r in ns if r[-1]==1][0]
    c=[0]*(2*d+3)
    for e in Az: c[2*e+2]^=1
    c[3]^=1;c[0]^=1
    P=galois.Poly(c[::-1],field=GF2); Fq=galois.Poly([1,1,1],field=GF2)
    q=((P//Fq)*Fq.derivative()).coefficients(order='asc'); hq=np.zeros(n,dtype=np.int64)
    for i,cf in enumerate(q):
        if cf: hq[i-1+2]^=1
    tau=np.zeros(n,dtype=np.int64); tau[0]=1
    for i in Az: tau[2*i+2]^=1
    vs=[tau,hq,np.array(g,dtype=np.int64)]
    M=np.eye(2*n,dtype=np.int64); det=[]
    rows=[]
    for N in range(1,80):
        M=T0m@M%2; E=idpow_fast(GF2(T1m@M%2),60000)
        if E is None: det.append('?'); continue
        E=np.array(E,dtype=np.int64); row=[]
        for h in vs:
            v=np.zeros(2*n,dtype=np.int64); v[n:]=h; row.append(int((E@v)[2]%2))
        rows.append(row); det.append(''.join(map(str,row)))
    R=1; Mk=K.copy()
    while not (Mk==I).all(): Mk=Mk@K; R+=1
    print(Az,"R",R,"rank",np.linalg.matrix_rank(GF2(np.array(rows))))
    print("  N: row", ' '.join(f"{N}:{s}" for N,s in enumerate(det,1) if s!='?' and s[2]=='1'))
