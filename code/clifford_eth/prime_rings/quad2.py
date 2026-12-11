import math,galois,pickle,numpy as np
from sympy import factorint
M=pickle.load(open('M.pkl','rb')); GF2=galois.GF(2)
for n in [47,71]:
    facs=galois.Poly([1]+[0]*(n-1)+[1],field=GF2).factors()[0]
    f=[p for p in facs if p.degree>1][0]; d=f.degree
    K=galois.GF(2**d,irreducible_poly=f); eta=K(2)
    ev=lambda S: sum((eta**(e%n) for e in S),K(0))
    g=K([[ev(M[i][j]) for j in range(4)] for i in range(4)])
    chi=g.characteristic_poly(); fs,ms=chi.factors()
    q=[p for p in fs if p.degree==2][0]; lin=[p for p in fs if p.degree==1]
    glid=[p for p in lin if any(p(eta**k)==0 for k in range(n))][0]; r=glid
    R=K(np.zeros((4,4),int)); P=K(np.eye(4,dtype=int))
    for c in r.coeffs[::-1]: R=R+c*P; P=P@g
    # order of root of q
    N=2**(2*d)-1; x=galois.Poly([1,0],field=K)
    for pr in factorint(N):
        while N%pr==0 and pow(x,N//pr,q)==galois.Poly([1],field=K): N//=pr
    for s in [4,8,12,16]:
        cols=[]
        for comp in range(4):
            for e in range(s):
                v=K([0,0,0,0]); v[comp]=eta**e
                w=R@v
                cols.append(np.concatenate([np.array(w[i].vector()) for i in range(4)]))
        A=GF2(np.array(cols).T)
        print(f"n={n} d={d} s={s}: kernel dim of local->non-glider-trivial map = {4*s-np.linalg.matrix_rank(A)}; o_q=2^{math.log2(N):.2f}; bound (2^(d+1)+2)/o_q = 2^{math.log2((2**(d+1)+2)/N):.1f}")
