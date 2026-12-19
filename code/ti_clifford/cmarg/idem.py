exec(open('pumpL.py').read().split("for Aexp in")[0])
def idpow(M):
    P=[GF(np.eye(M.shape[0],dtype=int))]
    for _ in range(600): P.append(P[-1]@M)
    for a in range(300):
        for q in range(1,300):
            if np.array_equal(P[a+q],P[a]):
                k=q
                while k<a: k+=q
                return P[k]
for Aexp in ([0,2,8],[0,2,8,14],[0,4,6,12]):
    T0,T1,lam,n=build(Aexp)
    rows=[]
    for l in range(1,8):
        for w in itertools.product((0,1),repeat=l):
            M=GF(np.eye(2*n,dtype=int))
            for x in w: M=(T1 if x else T0)@M
            e=idpow(M); assert np.array_equal(e@e,e)
            rows.append(lam@e)
        print(Aexp,"|w|<=",l,"span{lam e_w}",np.linalg.matrix_rank(GF(np.array(rows))),"target",2*n-2,flush=True)
