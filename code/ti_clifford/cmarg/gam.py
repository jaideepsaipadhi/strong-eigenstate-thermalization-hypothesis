exec(open("idembase.py").read())
for Aexp in ([0,2,8],[0,2,8,14],[0,4,6,12]):
    T0,T1,lam,n=build(Aexp)
    (n0,p0),(n1,p1)=nu_p(T0),nu_p(T1); p=math.lcm(p0,p1); R=p
    while R<max(n0,n1,8): R+=p
    E1=GF(np.eye(2*n,dtype=int))
    for _ in range(R): E1=T1@E1
    G=E1[:n,n:]
    rk=[np.linalg.matrix_rank(np.linalg.matrix_power(G,k)) for k in range(1,8)]
    print(Aexp,"rank Gamma^k k=1..7:",rk)
