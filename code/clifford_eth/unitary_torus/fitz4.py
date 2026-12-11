import numpy as np,galois
exec(open('phase.py').read().split("k=5;")[0])
k=5;Q,F,z,U,ps,coords=build(k)
g=F.primitive_element
FQ=[F(0)]+[g**((Q+1)*m) for m in range(Q-1)]
idx={int(x):i for i,x in enumerate(FQ)}
def conj(x): return [x**(2**i) for i in range(k)]
TR=np.array([int(sum(conj(x),F(0))) for x in FQ])
E2=[]
for x in FQ:
    cj=conj(x); t=F(0)
    for a in range(k):
        for b in range(a+1,k): t+=cj[a]*cj[b]
    E2.append(int(t))
E2=np.array(E2)
# multiplication table in F_Q via index
mul=np.array([[idx[int(a*b)] for b in FQ] for a in FQ])
Uj=[np.eye(Q,dtype=complex)]
for j in range(Q+1): Uj.append(Uj[-1]@U)
cs=[z**(j+1) for j in range(Q)]
S=[c+c**-1 for c in cs]
one=F(1)
Rs={"s":lambda s:s,"1/s":lambda s:s**-1,"s^-2":lambda s:s**-2,"1/(1+s)":lambda s:(one+s)**-1 if s!=one else F(0),"s/(1+s)":lambda s:s*(one+s)**-1 if s!=one else F(0),"1/(s^2+s)":lambda s:(s*s+s)**-1 if s!=one else F(0),"1/s^3":lambda s:s**-3}
Ridx={n:np.array([idx[int(r(s))] for s in S]) for n,r in Rs.items()}
for vi in [1,3,5,7]:
    v=F(vi);P=ps(coords(v)).to_unitary_matrix(endian='little')
    tau=np.array([np.trace(Uj[j+1]@P)/np.trace(Uj[j+1]) for j in range(Q)])
    rat=tau/tau[0]; assert np.allclose(np.abs(rat.real),1)
    h=(rat.real<0).astype(int)
    hits=[]
    for n1,R1 in Ridx.items():
        for lam in range(Q):
            w=mul[lam][R1]           # index of lam*R(s)
            if len(set(TR[w]))>1: continue
            base=E2[w]
            for n2,R2 in Ridx.items():
                for mu in range(Q):
                    hh=(base+TR[mul[mu][R2]])%2
                    hh=hh^hh[0]
                    if (hh==(h^h[0])).all(): hits.append((n1,int(FQ[lam]),n2,int(FQ[mu])))
    # also pure linear
    lin=[(n2,int(FQ[mu])) for n2,R2 in Ridx.items() for mu in range(1,Q) if ((TR[mul[mu][R2]]^TR[mul[mu][R2]][0])==(h^h[0])).all()]
    print("v",vi,"N(v)",int(v**(Q+1)),"hits",hits[:3],"n",len(hits),"lin",lin[:2])
print("--- antisymmetric part via Tr(gamma c/(1+c)) ---")
D=2*k
T=[c*(one+c)**-1 for c in cs]
allF=[F(i) for i in range(2**D)]
trbig=lambda x:int(sum((x**(2**i) for i in range(D)),F(0)))
# matrix Tr(gamma t_j) via basis linearity
basisT=np.array([[trbig(F(2)**b*t) for t in T] for b in range(D)])  # D x Q
for vi in [1,3,5,7]:
    v=F(vi);P=ps(coords(v)).to_unitary_matrix(endian='little')
    tau=np.array([np.trace(Uj[j+1]@P)/np.trace(Uj[j+1]) for j in range(Q)])
    h=((tau/tau[0]).real<0).astype(int)
    sols=[]
    for gi in range(2**D):
        bits=np.array([(gi>>b)&1 for b in range(D)])
        hh=(bits@basisT)%2
        res=h^hh; res=res^res[0]
        if not res.any(): sols.append(gi)
    # residual symmetric check for best gamma: count
    print("v",vi,"pure Tr(gamma t) fits:",len(sols))
