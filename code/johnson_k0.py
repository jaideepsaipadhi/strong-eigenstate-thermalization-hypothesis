# K=0 sector with all layers: X on middle-layer K=0 block; [X,A1]=[X,Q]=0 and [Up^+ X Up, Q_k'] = 0 for every lower layer k'.
import numpy as np, itertools, sys, time
def run(L):
    k=(L-1)//2; t0=time.time()
    def reps(m):
        R=sorted({min(tuple(sorted((x+s)%L for x in c)) for s in range(L)) for c in itertools.combinations(range(L),m)})
        return R,{r:i for i,r in enumerate(R)}
    def canon(c): return min(tuple(sorted((x+s)%L for x in c)) for s in range(L))
    def ncl(s):
        ss=set(s); return sum(1 for x in s if (x-1)%L not in ss)
    lay={m:reps(m) for m in range(1,k+1)}
    def up(m):   # K=0 orbit basis M_{m-1} -> M_m (prime L: all orbits size L, orbit sums)
        R0,_=lay[m-1]; R1,i1=lay[m]; U=np.zeros((len(R1),len(R0)))
        for a,r in enumerate(R0):
            ss=set(r)
            for x in range(L):
                if x not in ss: U[i1[canon(tuple(ss|{x}))],a]+=1
        return U
    Rk,ik=lay[k]; n=len(Rk)
    A1=np.zeros((n,n))
    for a,r in enumerate(Rk):
        ss=set(r)
        for x in r:
            for y in range(L):
                if y not in ss: A1[ik[canon(tuple((ss-{x})|{y}))],a]+=1
    Q={m:np.diag([(-1.0)**ncl(r) for r in lay[m][0]]) for m in lay}
    rows=[]; I=np.eye(n)
    for M in (A1,Q[k]): rows.append(np.kron(M,I)-np.kron(I,M.T))
    Up=np.eye(n)
    for m in range(k,1,-1):
        Up=Up@up(m)                               # M_{m-1} -> M_k
        P=np.linalg.pinv(Up); Qm=Q[m-1]; nm=Qm.shape[0]
        # vec(P X Up) = kron(P, Up^T) vec(X)
        G=np.kron(P,Up.T)
        rows.append(np.kron(Qm,np.eye(nm))@G-np.kron(np.eye(nm),Qm.T)@G)
    M=np.vstack(rows); s=np.linalg.svd(M,compute_uv=False)
    null=n*n-(s>1e-9*s[0]).sum()
    print(f"L={L}: K=0 middle-layer block dim {n}; commutant dim with all-layer cluster parity = {null}  (dihedral at K=0: 2)  [{time.time()-t0:.1f}s]",flush=True)
for L in [int(x) for x in sys.argv[1:]]: run(L)
