exec(open("idembase.py").read())
for Aexp in ([0,2,8],[0,2,10],[0,2,8,14]):
    T0,T1,lam,n=build(Aexp)
    (n0,p0),(n1,p1)=nu_p(T0),nu_p(T1); p=math.lcm(p0,p1); R=p
    while R<max(n0,n1,8): R+=p
    def Pw(w):
        M=GF(np.eye(2*n,dtype=int))
        for x in w: M=(T1 if x else T0)@M
        return M
    E0=Pw([0]*R);E1=Pw([1]*R); Fb=E0.column_space().T
    words=[()]+[w for l in range(1,6) for w in itertools.product((0,1),repeat=l)]
    for nm,tf in (("t=empty",lambda s:()),("t=sbar",lambda s:tuple(1-x for x in s)),("t=s",lambda s:s)):
        rows=[lam@idpow(Pw(tf(s))@E1@Pw(s)@E0) for s in words]+[lam]
        print(Aexp,nm,"rank on F",np.linalg.matrix_rank(GF(np.array(rows))@Fb),"target",Fb.shape[1]-1,flush=True)
