exec(open("idembase.py").read())
exec(open("idfast.py").read())
import random
GF2=galois.GF(2); random.seed(3)
for t in range(5):
    dA=random.randint(3,8); Az=sorted({0,dA}|{i for i in range(1,dA) if random.random()<0.5})
    T0,T1,lam,n=build([2*i for i in Az])
    T0m=np.array(T0,dtype=np.int64);T1m=np.array(T1,dtype=np.int64)
    K=T1m[:n,:n]; L=T1m[n:,n:]; bad=0; M=np.eye(2*n,dtype=np.int64)
    for N in range(1,3*n):
        M=T0m@M%2
        if not (M[:n,:n]==np.outer(np.eye(n,dtype=np.int64)[:,2],np.eye(n,dtype=np.int64)[2])).all(): continue  # need L^N = pi
        GN=M[n:,:n]; KN=M[n:,n:]
        E=np.array(idpow_fast(GF2(T1m@M%2),8000),dtype=np.int64)
        Phi=np.zeros((n+1,n+1),dtype=np.int64); Phi[0,0]=1; Phi[0,3]=1
        Phi[1:,0]=GN@K[:,2]%2; Phi[1:,1:]=K@GN%2; Phi[3,3]^=1
        Ep=np.array(idpow_fast(GF2(Phi),8000),dtype=np.int64)
        for i in range(n):
            v=np.zeros(2*n,dtype=np.int64); v[n+i]=1
            u=np.zeros(n+1,dtype=np.int64); u[1:]=KN[:,i]
            bad+=((E@v)[2]-(Ep@u)[0])%2
    print(Az,"mismatches:",bad)
