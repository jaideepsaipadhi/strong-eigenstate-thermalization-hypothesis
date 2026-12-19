exec(open("idembase.py").read())
import random,numpy as np,galois
GF=galois.GF(2); random.seed(7)
for t in range(8):
    dA=random.randint(3,14); Az=sorted({0,dA}|{i for i in range(1,dA) if random.random()<0.5})
    T0,T1,lam,n=build([2*i for i in Az]); T=np.array(T1,dtype=int)
    K=GF(T[:n,:n]); L=GF(T[n:,n:]); Ki=np.linalg.inv(K)
    P=GF.Identity(n); P[2,2]=0
    res=[]
    for j in range(2,12):
        row=(np.linalg.matrix_power(Ki,j)@np.linalg.matrix_power(L,j)@P)[2]
        res.append(int(np.any(row!=0)))
    print(Az,"a0 K^-j L^j (1-pi) nonzero for j=2..11:",res)
