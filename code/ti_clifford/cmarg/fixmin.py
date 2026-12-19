exec(open("idembase.py").read())
exec(open("idfast.py").read())
import random
random.seed(21); out=[]
for t in range(14):
    dA=random.randint(3,10); Az=sorted({0,dA}|{i for i in range(1,dA) if random.random()<0.5})
    Aexp=[2*i for i in Az]; T0,T1,lam,n=build(Aexp); I=GF(np.eye(2*n,dtype=int))
    e0=GF(idpow_fast(T0,6000)%2); Fb=e0.column_space().T
    Fix=Fb@((T0+I)@Fb).null_space().T
    z=GF(np.zeros((2*n,1),dtype=int)); z[n+3,0]=1
    dF=Fix.shape[1]; inter=dF+1-np.linalg.matrix_rank(GF(np.hstack([np.array(Fix),np.array(z)])))
    rows=[]
    for N in range(0,30):
        Mx=T1@GF(np.linalg.matrix_power(np.array(T0,dtype=np.int64),N)%2)
        e=idpow_fast(Mx,6000)
        if e is not None: rows.append(GF(np.array(lam,dtype=np.int64)@e%2))
    V=np.array(GF(np.array(rows))@Fix)
    need=dF-inter; first=None
    for m in range(1,len(rows)+1):
        if np.linalg.matrix_rank(GF(V[:m]))==need: first=m-1;break
    out.append((dA,need,first))
print("(degA, target rank, smallest Nmax achieving it):",out)
