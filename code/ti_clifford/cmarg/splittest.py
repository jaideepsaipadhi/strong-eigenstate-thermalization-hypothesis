import galois,itertools
GF2=galois.GF(2)
def members(k,maxn=3):
    R=galois.Poly([1]+[0]*(2**k-2)+[1],field=GF2); fs=list(R.factors()[0]); out=[]
    for r in range(len(fs),0,-1):
        for sub in itertools.combinations(range(len(fs)),r):
            P=galois.Poly([1],field=GF2)
            for i in sub: P*=fs[i]
            c=P.coefficients(order='asc')
            if [i for i in range(1,len(c),2) if c[i]]==[3] and P.degree>=6:
                ev=[i for i in range(2,len(c),2) if c[i]]   # y^2 A(y^2) terms
                Aexp=[e-2 for e in ev]   # exponents of a=A(y^2) in y
                out.append((P.degree,Aexp))
                if len(out)>=maxn: return out
    return out
exec(open("idembase.py").read())
for k in (6,7):
    for deg,Aexp in members(k,2):
        T0,T1,lam,n=build(Aexp)
        (n0,p0),(n1,p1)=nu_p(T0),nu_p(T1); p=math.lcm(p0,p1); R=p
        while R<max(n0,n1,8): R+=p
        E0=GF(np.eye(2*n,dtype=int))
        for _ in range(R): E0=T0@E0
        Fb=E0.column_space().T
        rows=[lam]
        for a_ in range(0,p+2):
            for b_ in range(0,p+2):
                w=[0]*a_+[1]+[0]*b_
                M=GF(np.eye(2*n,dtype=int))
                for x in w: M=(T1 if x else T0)@M
                rows.append(lam@idpow(M))
        print("k",k,"deg P",deg,"A exps",Aexp,"periods",p0,p1,"p",p,"single-1 rank on F",np.linalg.matrix_rank(GF(np.array(rows))@Fb),"target",Fb.shape[1]-1,flush=True)
