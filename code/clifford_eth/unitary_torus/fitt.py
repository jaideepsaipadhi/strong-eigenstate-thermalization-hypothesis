import numpy as np
exec(open('phase.py').read().split("k=5;")[0])
for k in [4,6]:
    Q,F,z,U,ps,coords=build(k); D=2*k; one=F(1)
    Uj=[np.eye(Q,dtype=complex)]
    for j in range(Q+1): Uj.append(Uj[-1]@U)
    cs=[z**(j+1) for j in range(Q)]; T=[c*(one+c)**-1 for c in cs]
    trbig=lambda x:int(sum((x**(2**i) for i in range(D)),F(0)))
    basisT=np.array([[trbig(F(2)**b*t) for t in T] for b in range(D)])
    G=np.array([[(gi>>b)&1 for b in range(D)] for gi in range(2**D)])
    HH=(G@basisT)%2; HH^=HH[:,[0]]
    print("Q",Q,"dim of function space",np.linalg.matrix_rank(basisT.astype(float)),"(real rank, info only)")
    for vi in [1,3,5,7,9]:
        v=F(vi);P=ps(coords(v)).to_unitary_matrix(endian='little')
        tau=np.array([np.trace(Uj[j+1]@P)/np.trace(Uj[j+1]) for j in range(Q)])
        h=((tau/tau[0]).real<0).astype(int); h^=h[0]
        n=int((HH==h).all(1).sum())
        print("  v",vi,"exact fits:",n)
