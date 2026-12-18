exec(open("idembase.py").read())
exec(open("idfast.py").read())
import random
random.seed(9); bad=0
for t in range(20):
    dA=random.randint(3,12); Az=sorted({0,dA}|{i for i in range(1,dA) if random.random()<0.5})
    T0,T1,lam,n=build([2*i for i in Az]); e1=idpow_fast(T1,8000)
    G=e1[:n,n:]%2
    row=G[2]  # a0 of Gamma x as functional
    em2=np.zeros(n,dtype=np.int64); em2[0]=1
    if not np.array_equal(row,em2): bad+=1
print("members where a0∘Γ != e_{-2}:",bad,"of 20")
