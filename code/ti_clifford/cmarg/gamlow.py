exec(open("idembase.py").read())
exec(open("idfast.py").read())
import random
random.seed(9)
for t in range(6):
    dA=random.randint(3,12); Az=sorted({0,dA}|{i for i in range(1,dA) if random.random()<0.5})
    T0,T1,lam,n=build([2*i for i in Az]); e1=idpow_fast(T1,8000)
    G=e1[:n,n:]%2
    print(Az,"rows y^-2:",[i-2 for i in range(n) if G[0,i]],"y^-1:",[i-2 for i in range(n) if G[1,i]])
