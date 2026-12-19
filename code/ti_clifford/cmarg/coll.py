exec(open("idembase.py").read())
for Aexp in ([0,2,8],[0,2,10]):
    T0,T1,lam,n=build(Aexp)
    (n0,p0),(n1,p1)=nu_p(T0),nu_p(T1); p=math.lcm(p0,p1); R=p
    while R<max(n0,n1,8): R+=p
    def Pw(w):
        M=GF(np.eye(2*n,dtype=int))
        for x in w: M=(T1 if x else T0)@M
        return M
    E0=Pw([0]*R);E1=Pw([1]*R)
    rows=[lam]
    words=[()]+[w for l in range(1,5) for w in itertools.product((0,1),repeat=l)]
    for s in words:
        for t in words:
            M=Pw(t)@E1@Pw(s)@E0   # 0^R s 1^R t
            rows.append(lam@idpow(M))
    Fb=E0.column_space().T
    print(Aexp,"on F: dim",Fb.shape[1],"rank",np.linalg.matrix_rank(GF(np.array(rows))@Fb))
    print(Aexp,"span{lam (P_t E1 P_s E0)^w}, |s|,|t|<=3:",np.linalg.matrix_rank(GF(np.array(rows))),"target",2*n-2,flush=True)
