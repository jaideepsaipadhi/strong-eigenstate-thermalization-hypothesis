exec(open("idembase.py").read())
exec(open("idfast.py").read())
import random
random.seed(8); tot=0
for t in range(10):
    dA=random.randint(3,12); Az=sorted({0,dA}|{i for i in range(1,dA) if random.random()<0.5})
    T0,T1,lam,n=build([2*i for i in Az])
    G=np.array(idpow_fast(T1,8000),dtype=np.int64)[:n,n:]
    P=np.zeros((n,n),dtype=np.int64)
    for c in range(1,n):            # columns y^k, k=c-2 >= -1
        k=c-2
        if k<=0: continue
        j=1
        while k%(2**j)==0:
            e=k+1-2**j; P[e+2,c]^=1; j+=1
    bad=int((G[:,1:]!=P[:,1:]).sum()); tot+=bad; print(Az,"mismatch entries (cols k>=-1):",bad)
print("total",tot)
