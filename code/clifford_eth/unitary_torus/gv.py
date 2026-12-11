import numpy as np
exec(open('phase.py').read().split("k=5;")[0])
k=5;Q,F,z,U,ps,coords=build(k);D=2*k;one=F(1)
Uj=[np.eye(Q,dtype=complex)]
for j in range(Q+1): Uj.append(Uj[-1]@U)
cs=[z**(j+1) for j in range(Q)]; T=[c*(one+c)**-1 for c in cs]
trbig=lambda x:int(sum((x**(2**i) for i in range(D)),F(0)))
basisT=np.array([[trbig(F(2)**b*t) for t in T] for b in range(D)])
G=np.array([[(gi>>b)&1 for b in range(D)] for gi in range(2**D)])
HH=(G@basisT)%2; HH^=HH[:,[0]]
out=[]
for vi in [1,2,3,4,5,6,7,9,10,17,33,100,200,500,777]:
    v=F(vi);P=ps(coords(v)).to_unitary_matrix(endian='little')
    tau=np.array([np.trace(Uj[j+1]@P)/np.trace(Uj[j+1]) for j in range(Q)])
    h=((tau/tau[0]).real<0).astype(int); h^=h[0]
    gi=int(np.nonzero((HH==h).all(1))[0][0]); gam=F(gi); g=gam+gam**Q
    out.append((v,g))
for name,f in [("N",lambda v:v**(Q+1)),("N^-1",lambda v:v**-(Q+1)),("v^2+vbar^2",lambda v:v*v+v**(2*Q)),("N^2",lambda v:v**(2*Q+2)),("sqrtN",lambda v:(v**(Q+1))**(Q//2))]:
    print(name, len(set(int(g/f(v)) for v,g in out if f(v)!=F(0))))
print([(int(v),int(g),int(v**(Q+1))) for v,g in out][:6])
