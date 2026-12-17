exec(open('/tmp/phisolve.py').read().split("# unknowns")[0].replace("A={0,2,8}","A={0,4,6}"))
print("T irreducible",T.is_irreducible(),T.degree)
import random
random.seed(9)
rowsP=[];rowsJ=[]
for _ in range(400):
    f={random.randint(-12,12) for _ in range(7)};g={random.randint(-12,12) for _ in range(7)}
    for _ in range(40): f,g=random.choice((T0,T1))(f,g)
    p=rv(Phi(f,g));l=1 if 0 in f else 0
    rowsP.append(p);rowsJ.append(np.append(p,l))
G2=galois.GF(2)
print("rank Phi on stable states",np.linalg.matrix_rank(G2(np.array(rowsP))),"rank [Phi|lambda0]",np.linalg.matrix_rank(G2(np.array(rowsJ))))
K2=16
def full(f,g):
    v=np.zeros(2*(2*K2+1),dtype=np.uint8)
    for e in f:
        if abs(e)<=K2: v[e+K2]=1
    for e in g:
        if abs(e)<=K2: v[2*K2+1+e+K2]=1
    return v
random.seed(10);S=[];P=[];Lv=[]
for _ in range(600):
    f={random.randint(-12,12) for _ in range(7)};g={random.randint(-12,12) for _ in range(7)}
    for _ in range(40): f,g=random.choice((T0,T1))(f,g)
    assert all(abs(e)<=K2 for e in f|g)
    S.append(full(f,g));P.append(rv(Phi(f,g)));Lv.append(1 if 0 in f else 0)
S=G2(np.array(S));print("stable state space dim (sampled):",np.linalg.matrix_rank(S))
# kernel of Phi within stable span: states with Phi=0
M=G2(np.hstack([np.array(P),np.array(S,dtype=np.uint8)]))
print("rank [Phi|state]",np.linalg.matrix_rank(M))
# max support of stable states
import itertools
random.seed(10);states=[]
for _ in range(300):
    f={random.randint(-12,12) for _ in range(7)};g={random.randint(-12,12) for _ in range(7)}
    for _ in range(40): f,g=random.choice((T0,T1))(f,g)
    states.append((f,g))
cols=[]
for Lw in range(0,11):
    for w in itertools.product((0,1),repeat=Lw):
        col=[]
        for f,g in states:
            for d in w: f,g=(T1 if d else T0)(f,g)
            col.append(1 if 0 in f else 0)
        cols.append(col)
O=G2(np.array(cols).T)
print("observable rank of stable states (all words len<=8):",np.linalg.matrix_rank(O))
OP=G2(np.hstack([np.array(cols).T,np.array([rv(Phi(f,g)) for f,g in states])]))
print("rank [observables | Phi]:",np.linalg.matrix_rank(OP))
Ob=np.array(cols).T.astype(np.uint8);Ph=np.array([rv(Phi(f,g)) for f,g in states])
# find combination c of states with Ob^T c = 0 (all readouts vanish) but Ph^T c != 0
Mt=G2(Ob.T)   # rows=observables, cols=states
ns=Mt.null_space()
vals=set()
for c in ns:
    c=np.array(c,dtype=np.uint8)
    p=(c@Ph)%2
    if p.any(): vals.add(''.join(map(str,p)))
print("Phi values of unobservable combinations:",vals)
print("Phi of constant 1 class:",''.join(map(str,rv({-1}))))  # Phi(f=0,g=1)= y^{-1}; check rep of 1:
print("rep of 1:",''.join(map(str,rv({0}))))
