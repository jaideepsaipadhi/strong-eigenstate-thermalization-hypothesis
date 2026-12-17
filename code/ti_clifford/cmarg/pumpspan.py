exec(open('/tmp/lamphi.py').read().split("import itertools")[0])
import itertools
random.seed(10);states=[]
for _ in range(300):
    f={random.randint(-12,12) for _ in range(7)};g={random.randint(-12,12) for _ in range(7)}
    for _ in range(40): f,g=random.choice((T0,T1))(f,g)
    states.append((f,g))
def key(f,g): return (frozenset(f),frozenset(g))
# T0 period on stable states
for L in range(1,200):
    ok=True
    for f,g in states[:30]:
        a,b=f,g
        for _ in range(L): a,b=T0(a,b)
        if key(a,b)!=key(f,g): ok=False;break
    if ok: print("T0 period L =",L);break
def readout(m,f,g):
    while m:   # LSB first
        f,g=(T1 if m&1 else T0)(f,g); m>>=1
    return 1 if 0 in f else 0
for Amax in (16,64,256):
    cols=[[readout(a*((1<<L)-1),f,g) for f,g in states] for a in range(1,Amax+1)]
    print("pump a<=%d: readout rank"%Amax,np.linalg.matrix_rank(G2(np.array(cols).T)))
