import galois,numpy as np,itertools,sys
GF=galois.GF(2)
def build(Aexp):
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
                if lo<=e<=hi: M[e-lo,i]=1
        return GF(M)
    K=mat(Kf); L=mat(Lam); Z=GF(np.zeros((n,n),dtype=int))
    T0=GF(np.block([[L,Z],[L,K]])); T1=GF(np.block([[K,L],[Z,L]]))
    a0=[1 if lo+i==0 else 0 for i in range(n)]
    lam=GF(a0+[0]*n); return T0,T1,lam,n
def rf(lam,T0,T1,w):
    f=lam
    for x in reversed(w): f=f@(T1 if x else T0)
    return f
def run(Aexp,K=6):
    T0,T1,lam,n=build(Aexp)
    for k in range(1,K+1):
        A=[rf(lam,T0,T1,w) for m in range(k+1) for w in itertools.product((0,1),repeat=m)]
        P=[rf(lam,T0,T1,list(u)+[1-x for x in u]) for m in range(k+1) for u in itertools.product((0,1),repeat=m)]
        rA=np.linalg.matrix_rank(GF(np.array(A))); rP=np.linalg.matrix_rank(GF(np.array(P))); rAP=np.linalg.matrix_rank(GF(np.array(A+P)))
        print(Aexp,"k",k,"words<=k",rA,"pumps|u|<=k",rP,"union",rAP,"target",2*n-2)
for A in ([0,2,8],[0,2,8,14]): run(A)
