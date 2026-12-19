exec(open("idembase.py").read())
for Aexp in ([0,2,8],[0,2,8,14],[0,4,6,12],[0,2,10]):
    T0,T1,lam,n=build(Aexp)
    for fam in ("0^a1^b","0^a1^b0^c"):
        rows=[]
        rng=range(1,9)
        for a in rng:
            for b in rng:
                for c in (range(0,5) if fam.endswith("c") else [0]):
                    w=[0]*a+[1]*b+[0]*c
                    M=GF(np.eye(2*n,dtype=int))
                    for x in w: M=(T1 if x else T0)@M
                    rows.append(lam@idpow(M))
        print(Aexp,fam,"span",np.linalg.matrix_rank(GF(np.array(rows))),"target",2*n-2,flush=True)
