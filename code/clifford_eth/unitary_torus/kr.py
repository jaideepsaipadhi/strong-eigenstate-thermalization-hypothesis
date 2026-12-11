import galois,numpy as np,stim,itertools,sys
def run(k):
    Q=2**k;F=galois.GF(2**(2*k));D=2*k
    basis=[F(2)**i for i in range(D)]
    vec=lambda x: np.array(x.vector()[::-1],dtype=int)  # coeffs low->high
    tr=lambda x: int((sum((x**(2**j) for j in range(D)),F(0))))  # absolute trace
    form=lambda x,y: tr(x*y**Q)
    # symplectic basis
    vs=list(basis); es=[];fs=[]
    while vs:
        e=vs.pop(0)
        j=next((i for i,w in enumerate(vs) if form(e,w)),None)
        if j is None: vs.append(e); continue
        f=vs.pop(j); es.append(e); fs.append(f)
        vs=[w+ (F(form(w,f))*e) + (F(form(w,e))*f) for w in vs]
    B=es+fs  # X_i <-> e_i, Z_i <-> f_i
    Bm=np.array([vec(b) for b in B]).T % 2
    Binv=np.array(galois.GF2(Bm).__invert__() if False else np.linalg.inv(galois.GF2(Bm)))
    # zeta: generator of norm-1 torus of order Q+1
    z=F.primitive_element**(Q-1)
    def coords(x): return (Binv@ (vec(x)%2))%2
    def ps(c):
        s=stim.PauliString(k)
        for i in range(k):
            xb,zb=c[i],c[k+i]; s[i]= 0 if not xb and not zb else (1 if xb and not zb else (2 if xb and zb else 3))
        return s
    # conjugation: basis element b -> z*b ; check symplectic form preserved (form(zx,zy)=N(z)form = form)
    T=stim.Tableau.from_conjugated_generators(xs=[ps(coords(z*es[i])) for i in range(k)],zs=[ps(coords(z*fs[i])) for i in range(k)])
    U=T.to_unitary_matrix(endian='little')
    w,V=np.linalg.eig(U)
    # orthonormalize within (possibly) degenerate eigenspaces via Schur
    import scipy.linalg as sl
    Tm,Z=sl.schur(U,output='complex')
    worst=0
    for bits in itertools.product([0,1],repeat=2*k):
        if not any(bits): continue
        P=ps(bits).to_unitary_matrix(endian='little')
        d=np.abs(np.einsum('ij,ik,kj->j',Z.conj(),P,Z))
        worst=max(worst,d.max())
    mult=np.unique(np.round(np.angle(np.diag(Tm)),6),return_counts=True)[1]
    print(f"k={k} Q={Q}: max_eig max_Pauli |<P>| = {worst:.4f}; 2/sqrt(Q)={2/np.sqrt(Q):.4f}; eigen-multiplicities {sorted(set(mult))}")
for k in [2,3,4,5,6]: run(k)
