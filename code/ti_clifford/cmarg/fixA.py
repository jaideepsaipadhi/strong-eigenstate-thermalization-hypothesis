import galois,sys,itertools,numpy as np
GF=galois.GF(2)
def run(Aexp):
    d=max(Aexp)//2; lo,hi=-2,2*d; n=hi-lo+1
    Ay={e//2 for e in Aexp}
    def Lam(v): return {k//2 for k in v if k%2==0}
    def mul(a,b):
        r=set()
        for x in a:
            for y in b: r^={x+y}
        return r
    def K(v): return mul(Ay^{-1},Lam(v)) ^ Lam(mul({1},v))
    def Lop(v): return Lam(v)
    def vec(v): return [1 if (lo+i) in v else 0 for i in range(n)]
    def a0(v): return 1 if 0 in v else 0
    tau=set(Aexp)^{1,-2}
    # P=y^2 tau as poly
    P=mul({2},tau); c=[0]*(max(P)+1)
    for e in P: c[e]=1
    p=galois.Poly(c[::-1],field=GF); fs,_=p.factors()
    vs=[]
    for F in fs:
        G=p//F; Fp=F.derivative(); Q=G*Fp
        q={i for i,cf in enumerate(Q.coefficients(order='asc')) if cf}
        hF={e-1 for e in q}; F1=int(F.coefficients(order='asc')[1]) if F.degree>=1 else 0
        v=hF ^ (tau if F1 else set()); vs.append(v)
        assert all(lo<=e<=hi for e in v), v
    # readouts psi_{a,c}(v)=a0(X_a K^c v), X_a = sum_{i<a} K^i L^{a-i}
    def X(a,v):
        tot=set()
        for i in range(a):
            w=v
            for _ in range(a-i): w=Lop(w)
            for _ in range(i): w=K(w)
            tot^=w
        return tot
    print(Aexp,"r=",len(fs),"fixed? ",[K(v)==v for v in vs],"a0:",[a0(v) for v in vs])
    for amax in range(1,8):
        M=[[a0(X(a,v)) for v in vs] for a in range(1,amax+1)]
        print("  a<=",amax,"rank on {v_F}:",np.linalg.matrix_rank(GF(np.array(M))) if M else 0)
for A in ([0,2,8],[0,2,10],[0,2,8,12]): run(A)
