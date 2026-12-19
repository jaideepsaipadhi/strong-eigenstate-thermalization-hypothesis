exec(open("idembase.py").read())
exec(open("idfast.py").read())
GF2=galois.GF(2)
for Az in [[0,2,3,5,6,7,8],[0,1,3,4],[0,3],[0,1,2,3]]:
    T0,T1,lam,n=build([2*i for i in Az])
    T0m=GF2(np.array(T0,dtype=np.int64));T1m=np.array(T1,dtype=np.int64)
    K=GF2(T1m[:n,:n]); R=1; M=K.copy()
    while not (M==GF2.Identity(n)).all(): M=M@K; R+=1
    v=np.zeros(2*n,dtype=np.int64); v[n:]=T1m[:n,2]   # Y(K1)=Y(K^{-N}1)
    base=R*((3*n)//R+2); s=''
    for q in range(0,12):
        N=base+q*R-1
        TN=np.array(np.linalg.matrix_power(T0m,N),dtype=np.int64)
        E=np.array(idpow_fast(GF2(T1m@TN%2),20000),dtype=np.int64); s+=str(int((E@v)[2]%2))
    print(Az,"R",R,"eps for N=base+qR-1, q=1..8:",s)
