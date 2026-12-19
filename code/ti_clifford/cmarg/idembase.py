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
