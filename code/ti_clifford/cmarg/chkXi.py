exec(open('pumpL.py').read().split("for Aexp in")[0])
for Aexp in ([0,2,8],[0,2,8,14],[0,4,6,12]):
    T0,T1,lam,n=build(Aexp)
    (n0,p0),(n1,p1)=nu_p(T0),nu_p(T1); p=math.lcm(p0,p1)
    R=p
    while R<max(n0,n1,8): R+=p
    E1=GF(np.eye(2*n,dtype=int))
    for _ in range(R): E1=T1@E1
    K=T1[:n,:n]
    KR=GF(np.eye(n,dtype=int))
    for _ in range(R): KR=K@KR
    idem=np.array_equal(E1@E1,E1)
    Ktriv=np.array_equal(KR,GF(np.eye(n,dtype=int)))
    # check second comp = a0(g)*1
    blk=E1[n:,n:]; one=np.zeros(n,dtype=int); one[2]=1
    ok2=np.array_equal(np.array(blk),np.outer(one,one)) and not np.array(E1[n:,:n]).any()
    print(Aexp,"p",p,"R",R,"E1 idempotent",idem,"K^R=I",Ktriv,"second comp=a0(g)1",ok2)
