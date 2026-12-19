exec(open("idembase.py").read())
exec(open("idfast.py").read())
import random
random.seed(3); res=[]
for t in range(25):
    dA=random.randint(3,14)
    Az=sorted({0,dA}|{i for i in range(1,dA) if random.random()<0.5})
    Aexp=[2*i for i in Az]; T0,T1,lam,n=build(Aexp)
    e1=idpow_fast(T1,6000)
    h=np.zeros(2*n,dtype=np.int64)
    for e in Aexp: h[n+(e+2)]^=1
    h[n+0]^=1   # y^-2 at index 0 of g-block
    v=int((np.array(lam,dtype=np.int64)@e1@h)%2)
    res.append(v)
print("lam E1 Y(tau+y) over 25 random members:",res)
