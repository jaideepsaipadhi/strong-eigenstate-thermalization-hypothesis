import sys,random
L=open('/tmp/dump101.txt').read().split('\n')
i=L.index('M')
M={}
for l in L[i+1:i+17]:
    p=l.split(); M[(int(p[0]),int(p[1]))]=frozenset(int(x) for x in p[2:])
j=L.index('CLS'); recs=[l for l in L[j+1:] if l.strip()]
chi=set(tuple(map(int,l.split())) for l in open('/tmp/chi101.txt').read().split('\n')[1:] if l.strip())
# polys in (t,y): sets of (a,b)
def add(p,q): return p^q
def mul(p,q):
    r=set()
    for (a,b) in p:
        for (c,d) in q:
            r^={(a+c,b+d)}
    return r
def ent(a,b): # (tI+M)_ab
    s={(0,e) for e in M[(a,b)]}
    if a==b: s^={(1,0)}
    return s
T=[[ent(a,b) for b in range(4)] for a in range(4)]
def det3(m):
    r=set()
    for (i,j,k) in [(0,1,2),(1,2,0),(2,0,1),(0,2,1),(2,1,0),(1,0,2)]:
        r^=mul(mul(m[0][i],m[1][j]),m[2][k])
    return r
adj=[[None]*4 for _ in range(4)]
for a in range(4):
    for b in range(4):
        minor=[[T[r][c] for c in range(4) if c!=a] for r in range(4) if r!=b]
        adj[a][b]=det3(minor)   # adj_{ab} = cofactor_{ba}, char 2 no signs
sig={0:2,1:3,2:0,3:1}
def cart(g):
    r=set()
    for (a,b) in g:
        for (c,d) in chi:
            if (a+c)%2==0 and (b+d)%2==0: r^={((a+c)//2,(b+d)//2)}
    return r
X=[];Y=[]
for rec in recs[:200]:
    code_s,*parts=rec.split(' |'); code=int(code_s,16)
    v=[set() for _ in range(4)]
    w=0
    while code>>(4*w): w+=1
    for c in range(w):
        bb=(code>>(4*c))&15
        for a in range(4):
            if bb>>a&1: v[a]^={c}
    q=set()
    for a in range(4):
        for b in range(4):
            if not v[a] or not v[b]: continue
            left={(0,-e) for e in v[a]}; right={(0,e) for e in v[b]}
            q^=mul(mul(left,adj[sig[a]][b]),right)
    g={(a+1,b) for (a,b) in q}
    for _ in range(120): g=cart(g)
    X.append(frozenset(g))
    st=[frozenset(int(x) for x in p.split()) for p in parts]
    Y.append(tuple(st))
# encode as bit vectors
allX=sorted(set().union(*X)); ix={m:i for i,m in enumerate(allX)}
allY=sorted({(n,e) for y in Y for n in range(4) for e in y[n]}); iy={m:i for i,m in enumerate(allY)}
xv=[sum(1<<ix[m] for m in x) for x in X]
yv=[sum(1<<iy[(n,e)] for n in range(4) for e in y[n]) for y in Y]
def rank(vs):
    basis={}
    for r in vs:
        while r:
            p=r.bit_length()-1
            if p in basis: r^=basis[p]
            else: basis[p]=r;break
    return len(basis)
sh=len(allY)
print("rank toric-Cartier classes:",rank(xv)," rank automaton classes:",rank(yv)," rank joint:",rank([ (x<<sh)|y for x,y in zip(xv,yv)]))
print("support of toric classes (lattice points used):",len(allX))
