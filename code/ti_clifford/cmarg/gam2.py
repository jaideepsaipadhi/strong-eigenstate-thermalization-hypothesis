exec(open("idembase.py").read())
for Aexp in ([0,2,8],[0,2,8,14]):
    T0,T1,lam,n=build(Aexp)
    (n0,p0),(n1,p1)=nu_p(T0),nu_p(T1); p=math.lcm(p0,p1); R=p
    while R<max(n0,n1,8): R+=p
    E1=GF(np.eye(2*n,dtype=int))
    for _ in range(R): E1=T1@E1
    G=E1[:n,n:]; K=T1[:n,:n]; L=T1[:n,n:]
    Z=lambda M: not np.array(M).any()
    print(Aexp,"GK=KG",np.array_equal(G@K,K@G),"GL=0",Z(G@L),"LG=0",Z(L@G),"G(K+L)=?",np.linalg.matrix_rank(G@(K+L)),
      "imG⊆kerG? ",Z(G@G),"rank G",np.linalg.matrix_rank(G),"rank K+L",np.linalg.matrix_rank(K+L),"G(K+I)",np.linalg.matrix_rank(G@(K+GF(np.eye(n,dtype=int)))))
