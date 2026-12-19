exec(open("idembase.py").read())
exec(open("idfast.py").read())
import random
GF2=galois.GF(2); random.seed(3)
for t in range(6):
    dA=random.randint(3,9); Az=sorted({0,dA}|{i for i in range(1,dA) if random.random()<0.5})
    T0,T1,lam,n=build([2*i for i in Az]); d=dA
    T1m=np.array(T1,dtype=np.int64); E0=np.array(idpow_fast(T0,8000),dtype=np.int64)
    E=np.array(idpow_fast(GF2((T1m@E0)%2),8000),dtype=np.int64)
    K=GF2(T1m[:n,:n]); L=GF2(T1m[n:,n:]); Ki=np.linalg.inv(K)
    Pm=GF2.Identity(n); Pm[2,2]=0
    G=GF2.Zeros((n,n)); M=GF2.Identity(n)
    for j in range(1,3*n): M=Ki@M; G=G+M@np.linalg.matrix_power(L,j)@Pm
    k1=np.array(K,dtype=np.int64)[:,2]  # K*1
    Gk1=np.array(G,dtype=np.int64)@k1%2; KG=np.array(K@G,dtype=np.int64)
    Phi=np.zeros((n+1,n+1),dtype=np.int64)  # coord 0 = c, 1.. = x
    Phi[0,0]=1; Phi[0,1+2]=1
    Phi[1:,0]=Gk1; Phi[1:,1:]=KG; Phi[1+2,1+2]^=1   # + x_0 * 1
    Ephi=np.array(idpow_fast(GF2(Phi),8000),dtype=np.int64)
    # compare on random K-fixed? compare on all Y(h)
    bad=0
    for i in range(n):
        v=np.zeros(2*n,dtype=np.int64); v[n+i]=1
        a=(E@v)[2]%2
        u=np.zeros(n+1,dtype=np.int64); u[1+i]=1
        b=(Ephi@u)[0]%2
        bad+= a!=b
    print(Az,"mismatches on all Y(e_i):",bad)
