import galois,numpy as np,stim,itertools
exec(open('kr.py').read().split("def run(k):")[0])
def build(k):
    Q=2**k;F=galois.GF(2**(2*k));D=2*k
    vec=lambda x: np.array(x.vector()[::-1],dtype=int)
    tr=lambda x: int(sum((x**(2**j) for j in range(D)),F(0)))
    form=lambda x,y: tr(x*y**Q)
    vs=[F(2)**i for i in range(D)];es=[];fs=[]
    while vs:
        e=vs.pop(0); j=next((i for i,w in enumerate(vs) if form(e,w)),None)
        if j is None: vs.append(e); continue
        f=vs.pop(j); es.append(e); fs.append(f)
        vs=[w+(F(form(w,f))*e)+(F(form(w,e))*f) for w in vs]
    Bm=galois.GF2(np.array([vec(b) for b in es+fs]).T%2); Binv=np.linalg.inv(Bm)
    coords=lambda x: np.array(Binv@galois.GF2(vec(x)%2),dtype=int)
    def ps(c):
        s=stim.PauliString(k)
        for i in range(k):
            xb,zb=c[i],c[k+i]; s[i]=0 if not xb and not zb else (1 if xb and not zb else (2 if xb and zb else 3))
        return s
    z=F.primitive_element**(Q-1)
    T=stim.Tableau.from_conjugated_generators(xs=[ps(coords(z*e)) for e in es],zs=[ps(coords(z*f)) for f in fs])
    U=T.to_unitary_matrix(endian='little')
    return Q,F,z,U,ps,coords
k=5;Q,F,z,U,ps,coords=build(k)
FQ=lambda x: x  # elements of F_Q inside F
trQ=lambda x: int(sum((x**(2**j) for j in range(k)),F(0)))
Uj=[np.eye(Q,dtype=complex)];
for j in range(Q): Uj.append(Uj[-1]@U)
phase0=np.trace(Uj[1])
print("tr U =",np.round(phase0,3), " tr U^j sample", [np.round(np.trace(Uj[j]),3) for j in range(1,5)])
for v in [F(1),F(3),F(5)]:
    P=ps(coords(v)).to_unitary_matrix(endian='little')
    t=[np.trace(Uj[j]@P)/np.trace(Uj[j]) for j in range(1,Q+1)]
    a=v**(Q+1)
    for name,r in [("1/(c+c^-1)",lambda c:(c+c**-1)**-1),("c/(1+c)^2",lambda c: c*(1+c)**-2)]:
        pred=[(-1)**trQ(a*r(z**j)) for j in range(1,Q+1)]
        ratio=[t[j]/pred[j] for j in range(Q)]
        print(f"v={int(v)} N(v)={int(a)} {name}: ratio values {set(np.round(ratio,3))}")
