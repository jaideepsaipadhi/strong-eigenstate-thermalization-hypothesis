exec(open("idembase.py").read())
import random,numpy as np
random.seed(5)
for t in range(5):
    dA=random.randint(3,12); Az=sorted({0,dA}|{i for i in range(1,dA) if random.random()<0.5})
    T0,T1,lam,n=build([2*i for i in Az])
    T1=np.array(T1,dtype=int); L=T1[n:,n:]; K=T1[:n,:n]; assert not T1[n:,:n].any()   # T1=[[K,L],[0,L]]
    G=np.zeros((n,n),int); Lp=np.eye(n,dtype=int); out=[]
    for m in range(1,40):
        Lp=(L@Lp)%2; G=(K@G+Lp)%2   # Gamma_m = K Gamma_{m-1} + L^m
        r=G[1]  # y^-1 row
        ImL=L  # columns span Im L
        bad=((r@ImL)%2).any(); out.append(int(bad))
    print(Az,"row-1 nonzero on ImL at n=1..39:",''.join(map(str,out)))
