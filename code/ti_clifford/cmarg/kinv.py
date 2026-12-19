exec(open("idembase.py").read())
exec(open("idfast.py").read())
import random,numpy as np, galois
GF=galois.GF(2); random.seed(5)
for t in range(5):
    dA=random.randint(3,12); Az=sorted({0,dA}|{i for i in range(1,dA) if random.random()<0.5})
    T0,T1,lam,n=build([2*i for i in Az]); T1n=np.array(T1,dtype=int)
    K=GF(T1n[:n,:n]); L=GF(T1n[n:,n:]); Ki=np.linalg.inv(K)
    # series Gamma' = sum_j K^-j L^j (1-pi); compare with stable Gamma
    P=np.eye(n,dtype=int); P[:,2]=0  # 1-pi: kill y^0 coordinate (index 2)
    P=GF(P); G=GF.Zeros((n,n)); M=GF(np.eye(n,dtype=int))
    for j in range(1,3*n): M=Ki@M; G=G+ M@np.linalg.matrix_power(L,j)@P
    e1=idpow_fast(T1,8000); Gs=GF(np.array(e1,dtype=int)[:n,n:]%2)
    print(Az,"series==stable:",bool((G==Gs).all()),
      " K^-1 row-1:",[i-2 for i in range(n) if Ki[1,i]]," row-2:",[i-2 for i in range(n) if Ki[0,i]])
