exec(open("idembase.py").read())
for Aexp in ([0,2,8],[0,2,10],[0,2,8,14],[0,4,6,12]):
    T0,T1,lam,n=build(Aexp)
    (n0,p0),(n1,p1)=nu_p(T0),nu_p(T1); p=math.lcm(p0,p1); R=p
    while R<max(n0,n1,8): R+=p
    E0=GF(np.eye(2*n,dtype=int))
    for _ in range(R): E0=T0@E0
    Fb=E0.column_space().T
    for kind in ("one 1","one 0","both"):
        rows=[lam]
        for m in range(1,3*p+4):
            for a in range(m+1):
                b=m-a
                ws=[]
                if kind in("one 1","both"): ws.append([0]*a+[1]+[0]*b)
                if kind in("one 0","both"): ws.append([1]*a+[0]+[1]*b)
                for w in ws:
                    M=GF(np.eye(2*n,dtype=int))
                    for x in w: M=(T1 if x else T0)@M
                    rows.append(lam@idpow(M))
        print(Aexp,kind,"rank on F",np.linalg.matrix_rank(GF(np.array(rows))@Fb),"target",Fb.shape[1]-1,flush=True)
