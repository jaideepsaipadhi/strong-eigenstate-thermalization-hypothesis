exec(open('fam2.py').read().split("nlist=")[0])
import time
for n in [19,53,67,83,131]:
    t0=time.time()
    f=[p for p in galois.Poly([1]+[0]*(n-1)+[1],field=GF2).factors()[0] if p.degree>1][0]; d=f.degree; q0=2**(d//2)
    K=galois.GF(2**d,irreducible_poly=f); eta=K(2)
    ev=lambda S: sum((eta**(e%n) for e in S),K(0))
    g=K([[ev(M[i][j]) for j in range(4)] for i in range(4)])
    fs,ms=g.characteristic_poly().factors()
    N=2**(2*d)-1
    mults=[mult_small(p,K,N) for p in fs]
    kers=[]
    for p in fs:
        R=K(np.zeros((4,4),int)); P=K(np.eye(4,dtype=int))
        for c in p.coeffs[::-1]: R=R+c*P; P=P@g
        ker={}
        for s in [6,(n-1)//4,(n-1)//2]:
            cols=[]
            for comp in range(4):
                for e in range(s):
                    v=K([0,0,0,0]); v[comp]=eta**e; w=R@v
                    cols.append(np.concatenate([np.array(w[i].vector()) for i in range(4)]))
            ker[s]=4*s-np.linalg.matrix_rank(GF2(np.array(cols).T))
        kers.append(ker)
    mp=max(mults); B=2**2*(mp+1)*2*(2*2**d+2)*mp/(2**(2*d)-1)
    print(f"n={n} d={d} factor mults {list(ms)} orbit-multiplicity(no factor<2e4) {mults} kernels(local in V_p / V_p*) {kers} bound {B:.2e} [{time.time()-t0:.0f}s]",flush=True)
