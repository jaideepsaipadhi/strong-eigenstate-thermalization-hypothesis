exec(open('/tmp/jsymX.py').read().split("# solve J M0")[0])
# eventual image: iterate S <- span(T0 S + T1 S) until stable dimension
Mcur=np.eye(m,dtype=np.uint8)
def span_cols(M):
    r=np.array(G2(M.T).row_reduce(),dtype=np.uint8); r=r[r.any(axis=1)]; return r.T
B=np.eye(m,dtype=np.uint8)
for it in range(80):
    nb=span_cols(np.hstack([(M0@B)%2,(M1@B)%2]))
    if nb.shape[1]==B.shape[1]: break
    B=nb
print("eventual image dim:",B.shape[1])
k=B.shape[1]
# restrict T0,T1 to eventual image: solve B X = M B
def restrict(M):
    MB=(M@B)%2
    X=np.array(np.linalg.lstsq if False else 0)
    # solve via row reduction column by column
    cols=[]
    for j in range(k):
        aug=G2(np.hstack([B,MB[:,j:j+1]])).row_reduce();aug=np.array(aug,dtype=np.uint8)
        x=np.zeros(k,dtype=np.uint8);r=0
        for c in range(k):
            while r<aug.shape[0] and not aug[r,c]: break
            if r<aug.shape[0] and aug[r,c]==1 and not aug[r,:c].any(): x[c]=aug[r,k];r+=1
        assert np.array_equal((B@x)%2,MB[:,j])
        cols.append(x)
    return np.array(cols).T
R0=restrict(M0);R1=restrict(M1)
print("rank on eventual image: T0",np.linalg.matrix_rank(G2(R0)),"T1",np.linalg.matrix_rank(G2(R1)),"of",k)
def period(R):
    P=np.eye(k,dtype=np.uint8)
    for p in range(1,5000):
        P=(R@P)%2
        if np.array_equal(P,np.eye(k,dtype=np.uint8)): return p
    return None
print("period T0:",period(R0),"period T1:",period(R1))
# observable functionals: row vectors lam P_w on eventual image coords
lam=np.array([1 if 0 in unfull(B[:,i] @ np.eye(1) if False else (B[:,i]@np.eye(B.shape[0],dtype=np.uint8)[:0] if False else B[:,i]) ) else 0 for i in range(0)]) if False else None
# lambda0 on eventual-image basis vectors: B columns are coords in S-basis; state vector = coords @ S
lam=np.array([1 if 0 in unfull((B[:,i]@S)%2)[0] else 0 for i in range(k)],dtype=np.uint8)
F=[lam];Fs=G2(np.array([lam]))
frontier=[lam]
while frontier:
    nf=[]
    for f in frontier:
        for R in (R0,R1):
            g=(f@R)%2
            if np.linalg.matrix_rank(G2(np.vstack([np.array(F),g])))>len(F): F.append(g);nf.append(g)
    frontier=nf
Fm=np.array(F);d=len(F);print("observable functional space dim:",d)
# action of T0*,T1* on this space: f -> f R ; matrix in basis F
def dual(R):
    cols=[]
    for f in F:
        g=(f@R)%2
        aug=G2(np.vstack([Fm,g]).T).row_reduce();aug=np.array(aug,dtype=np.uint8)
        x=np.zeros(d,dtype=np.uint8);r=0
        for c in range(d):
            if r<aug.shape[0] and aug[r,c]==1 and not aug[r,:c].any(): x[c]=aug[r,d];r+=1
        cols.append(x)
    return np.array(cols).T
D0=dual(R0);D1=dual(R1)
print("rank T0* T1* on observables:",np.linalg.matrix_rank(G2(D0)),np.linalg.matrix_rank(G2(D1)),"of",d)
def period2(R):
    n_=R.shape[0];P=np.eye(n_,dtype=np.uint8)
    for p in range(1,5000):
        P=(R@P)%2
        if np.array_equal(P,np.eye(n_,dtype=np.uint8)): return p
    return None
print("periods:",period2(D0),period2(D1))
def nu_p(R):
    n_=R.shape[0];Pw=[np.eye(n_,dtype=np.uint8)]
    for a in range(1,400): Pw.append((R@Pw[-1])%2)
    for a in range(0,200):
        for p in range(1,200):
            if a+p<len(Pw) and np.array_equal(Pw[a+p],Pw[a]): return a,p
    return None
print("T0 (nu,p) on E:",nu_p(R0),"T1:",nu_p(R1))
print("T0* (nu,p) on observables:",nu_p(D0),"T1*:",nu_p(D1))
import itertools
def rk(L): return np.linalg.matrix_rank(G2(np.array(L)))
def fw(w):
    f=lam.copy()
    for x in w: f=(f@(R1 if x else R0))%2
    return f
for n in range(1,6):
    ev=[fw(w) for k in range(0,2*n+1,2) for w in itertools.product((0,1),repeat=k)]
    od=[fw(w) for k in range(1,2*n+1,2) for w in itertools.product((0,1),repeat=k)]
    print("len<=",2*n,"even",rk(ev),"odd",rk(od),"of",d)
D=(R0+R1)%2
print("rank T0+T1 on E:",np.linalg.matrix_rank(G2(D)),"of",k)
P=np.eye(k,dtype=np.uint8)
for o in range(1,20000):
    P=(D@P)%2
    if np.array_equal(P,np.eye(k,dtype=np.uint8)): print("order of T0+T1 on E:",o);break
