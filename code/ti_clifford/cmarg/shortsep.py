exec(open("idembase.py").read())
import sys
def strvecs(Aexp,W,T0,T1,n):
    lo=-2; d=max(Aexp)//2
    def mul(a,b):
        r=set()
        for x in a:
            for y in b: r^={x+y}
        return r
    Lam=lambda v:{k//2 for k in v if k%2==0}
    a=set(Aexp); b={1,-2}; tau=a^b; ab1=mul(a,b)^{0}
    t0=lambda f,g:(Lam(f),Lam(f^mul(tau,g)))
    bar=lambda v:{-k for k in v}
    out=[]
    for m1 in range(1<<W):
        for m2 in range(1<<W):
            v1={i for i in range(W) if m1>>i&1}; v2={i for i in range(W) if m2>>i&1}
            if not v1 and not v2: continue
            f=mul(bar(v1),v2)^mul(bar(v2),v1); g=mul(bar(v1),v1^mul(a,v2))^mul(bar(v2),mul(b,v1)^mul(ab1,v2))
            for _ in range(40): f,g=t0(f,g)   # normalize into F (T0-Fitting part)
            out.append([1 if lo+i in f else 0 for i in range(n)]+[1 if lo+i in g else 0 for i in range(n)])
    return GF(np.array(out))
for Aexp in ([0,2,8],[0,2,8,14],[0,2,10],[0,4,6,12]):
    T0,T1,lam,n=build(Aexp)
    for W in (2,3):
        S=strvecs(Aexp,W,T0,T1,n).T   # columns = states
        Sb=S.column_space().T
        z=GF(np.zeros((2*n,1),dtype=int)); z[n+3,0]=1   # (0,y): g-index of y^1 = lo+3 -> 1
        dimS=Sb.shape[1]; dimSZ=np.linalg.matrix_rank(GF(np.hstack([np.array(Sb),np.array(z)])))
        for B in (3,6,10):
            rows=[lam]
            for a_ in range(B+1):
                for b_ in range(B+1):
                    w=[0]*a_+[1]+[0]*b_
                    M=GF(np.eye(2*n,dtype=int))
                    for x in w: M=(T1 if x else T0)@M
                    rows.append(lam@idpow(M))
            r=np.linalg.matrix_rank(GF(np.array(rows))@Sb)
            print(Aexp,"W",W,"dim S",dimS,"(S+Z:",dimSZ,") a,b<=",B,"rank on S",r,flush=True)
