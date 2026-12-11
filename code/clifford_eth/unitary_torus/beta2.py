exec(open('beta.py').read().split("vs=[F(i)")[0])
def beta_of2(v):
    P=ps(coords(v)).to_unitary_matrix(endian='little')
    tau=[np.trace(Uj[j+1]@P)/np.trace(Uj[j+1]) for j in range(Q)]
    h=[0 if (t/tau[0]).real>0 else 1 for t in tau]
    A=np.array([[trF(F(2)**b*(cs[j]+cs[0])) for b in range(D)] for j in range(Q)])
    # brute force beta over all 2^D
    for bi in range(2**D):
        bits=[(bi>>b)&1 for b in range(D)]
        if all((A[j]@bits)%2==h[j] for j in range(Q)): return F(bi)
    return None
vs=[F(i) for i in [1,2,3,5,7,11,13,17,100,333]]
bs=[beta_of2(v) for v in vs]; print([None if b is None else int(b) for b in bs])
for e in [0,1,2,Q,2*Q,Q+1,2*(Q+1),-1,-2,Q+2,2*Q+1,3,Q-1,2*Q-2]:
    rat=[int(b/(v**e)) for b,v in zip(bs,vs) if b is not None]
    print(e, len(set(rat)))
