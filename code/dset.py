import itertools, math
h=1.1; c=math.cos(2*h); s=math.sin(2*h); TMAX=4
def pmul(p,q):
    if p=='I': return 1,q
    if q=='I': return 1,p
    if p==q: return 1,'I'
    t={('X','Y'):(1j,'Z'),('Y','Z'):(1j,'X'),('Z','X'):(1j,'Y')}
    if (p,q) in t: return t[(p,q)]
    ph,r=t[(q,p)]; return -ph,r
def mul(A,B):
    R={}
    for ka,a in A.items():
        for kb,b in B.items():
            d=dict(ka); ph=a*b
            for k,v in kb:
                f,r=pmul(d.get(k,'I'),v); ph*=f
                if r=='I': d.pop(k,None)
                else: d[k]=r
            key=tuple(sorted(d.items())); R[key]=R.get(key,0)+ph
    return {k:v for k,v in R.items() if abs(v)>1e-12}
def single(j,p):
    nb=lambda q:tuple(sorted([(j,q),(j-1,'Z'),(j+1,'Z')]))
    if p=='Z': return {nb('Y'):-c,nb('X'):-s}
    if p=='X': return {nb('X'):-c,nb('Y'):s}
    return {((j,'Z'),):-1}
def step(A):
    R={}
    for key,a in A.items():
        T={():a}
        for jp in key: T=mul(T,single(*jp))
        for k,v in T.items(): R[k]=R.get(k,0)+v
    return {k:v for k,v in R.items() if abs(v)>1e-12}
def anti(key,sig):  # does Pauli string key anticommute with sig (dict site->P)?
    n=0
    for j,p in key:
        q=sig.get(j,'I')
        if q!='I' and q!=p: n+=1
    return n%2==1
strings=[''.join(l) for w in (1,2) for l in itertools.product('IXYZ',repeat=w) if l[0]!='I' and l[-1]!='I']
for st in strings:
    sig={i:ch for i,ch in enumerate(st)}
    A={tuple(sorted(sig.items())):1.0}; D=[]
    for t in range(1,TMAX+1):
        A=step(A)
        for x in range(-t-3,t+4):
            sx={j+x:p for j,p in sig.items()}
            vals=set(anti(k,sx) for k in A)
            if vals=={True}: D.append((x,t))
    print(st, D)
