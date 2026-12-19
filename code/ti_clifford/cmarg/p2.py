exec(open('/tmp/lamphi.py').read().split("import itertools")[0])
import itertools
print("N =",T.degree)
random.seed(10);states=[]
for _ in range(300):
    f={random.randint(-12,12) for _ in range(7)};g={random.randint(-12,12) for _ in range(7)}
    for _ in range(40): f,g=random.choice((T0,T1))(f,g)
    states.append((f,g))
cols=[]
for Lw in range(0,10):
    for w in itertools.product((0,1),repeat=Lw):
        col=[]
        for f,g in states:
            for d in w: f,g=(T1 if d else T0)(f,g)
            col.append(1 if 0 in f else 0)
        cols.append(col)
Ob=G2(np.array(cols).T); r0=np.linalg.matrix_rank(Ob)
Gf=galois.GF(2**T.degree,irreducible_poly=T)
def tog(v):
    x=0
    for i in reversed(range(len(v))): x=x*2+int(v[i])
    return Gf(x)
Phis=[tog(rv(Phi(f,g))) for f,g in states]
res={}
for kint in range(1,2**T.degree):
    k=Gf(kint)
    tr=int((k+k**2+k**4+k**8+k**16+k**32+k**64+k**128+k**256+k**512)[()]) if False else None
    # trace via sum of conjugates
    t=Gf(0);x=k
    for _ in range(T.degree): t+=x; x=x**2
    trk=int(t)
    col=np.array([[int(sum(int(b) for b in bin(int(k*p))[2:])%2) if False else 0] for p in Phis])
    # Tr(k*p) bitwise
    vals=[]
    for p in Phis:
        s=Gf(0);x=k*p
        for _ in range(T.degree): s+=x;x=x**2
        vals.append(int(s))
    M=G2(np.hstack([np.array(cols).T,np.array(vals).reshape(-1,1)]))
    inspan=(np.linalg.matrix_rank(M)==r0)
    res.setdefault(trk,[0,0])[0 if inspan else 1]+=1
print("readout rank",r0,"| kappa by trace: {Tr: [in span, not in span]}",res)
