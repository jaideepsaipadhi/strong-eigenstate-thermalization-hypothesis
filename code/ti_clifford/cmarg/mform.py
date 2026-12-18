exec(open("idembase.py").read())
import random,numpy as np,galois
GF=galois.GF(2); random.seed(11); allok=True
for t in range(8):
    dA=random.randint(3,14); Az=sorted({0,dA}|{i for i in range(1,dA) if random.random()<0.5})
    T0,T1,lam,n=build([2*i for i in Az]); T=np.array(T1,dtype=int)
    K=GF(T[:n,:n]); L=GF(T[n:,n:]); M=np.linalg.inv(K)@L
    # predicted M x = x_even / y + x_{-2} tau/y ; index i <-> y^{i-2}
    tau={-2:1,1:1}
    for i in Az: tau[2*i]=tau.get(2*i,0)^1
    Mp=np.zeros((n,n),int)
    for c in range(n):
        e=c-2
        if e%2==0 and -2<=e-1: Mp[e-1+2,c]^=1
        if e==-2:
            for k,v in tau.items():
                if v and -2<=k-1<=n-3: Mp[k-1+2,c]^=1
    ok=(np.array(M,dtype=int)==Mp).all(); allok&=ok; print(Az,ok)
print("all",allok)
