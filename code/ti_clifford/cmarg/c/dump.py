import numpy as np,sys
Aexp=eval(open(sys.argv[1]).read())
d=max(Aexp)//2; lo,hi=-2,2*d; n=hi-lo+1; Ay={e//2 for e in Aexp}
Lam=lambda v:{k//2 for k in v if k%2==0}
def mul(a,b):
    r=set()
    for x in a:
        for y in b: r^={x+y}
    return r
Kf=lambda v: mul(Ay^{-1},Lam(v))^Lam(mul({1},v))
def mat(op):
    M=np.zeros((n,n),dtype=int)
    for i in range(n):
        for e in op({lo+i}):
            assert lo<=e<=hi; M[e-lo,i]=1
    return M
K=mat(Kf); L=mat(Lam); Z=np.zeros((n,n),dtype=int)
T0=np.block([[L,Z],[L,K]]); T1=np.block([[K,L],[Z,L]])
with open(sys.argv[2],'w') as f:
    f.write(f"{2*n} {n}\n")
    for M in (T0,T1):
        for r in M: f.write(''.join(map(str,r))+"\n")
print("dim E",2*n)
