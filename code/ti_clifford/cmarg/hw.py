import sys
from math import gcd
lines=sys.stdin.read().split('\n')
mono=set(tuple(map(int,l.split())) for l in lines[1:] if l.strip())
P=sorted(mono)
def cross(o,a,b):return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
lo=[];up=[]
for p in P:
    while len(lo)>=2 and cross(lo[-2],lo[-1],p)<=0: lo.pop()
    lo.append(p)
for p in reversed(P):
    while len(up)>=2 and cross(up[-2],up[-1],p)<=0: up.pop()
    up.append(p)
H=lo[:-1]+up[:-1]
def inside(q):
    n=len(H)
    for i in range(n):
        a,b=H[i],H[(i+1)%n]
        if cross(a,b,q)<=0: return False
    return True
xs=[p[0] for p in P];ys=[p[1] for p in P]
I=[(x,y) for x in range(min(xs),max(xs)+1) for y in range(min(ys),max(ys)+1) if inside((x,y))]
g=len(I);idx={u:i for i,u in enumerate(I)}
# Cartier-Manin: A[u][v] = coeff of (2v-u) in chi
rows=[]
for u in I:
    r=0
    for v in I:
        m=(2*v[0]-u[0],2*v[1]-u[1])
        if m in mono: r|=1<<idx[v]
    rows.append(r)
def matmul(Arows,Brows):
    out=[]
    for r in Arows:
        acc=0;j=0;x=r
        while x:
            if x&1: acc^=Brows[j]
            x>>=1;j+=1
        out.append(acc)
    return out
def rank(rows):
    basis={};rk=0
    for r in rows:
        while r:
            p=r.bit_length()-1
            if p in basis: r^=basis[p]
            else: basis[p]=r;rk+=1;break
    return rk
M=rows[:]
for _ in range(7): M=matmul(M,M)  # A^128
print(lines[0].strip(),"| g =",g,"| rank A =",rank(rows),"| 2-rank (stable rank A^128) =",rank(M))
# stable column space: span of columns of A^128 -> use transpose rows
n=g
def transpose(rows):
    T=[0]*n
    for i,r in enumerate(rows):
        j=0;x=r
        while x:
            if x&1: T[j]|=1<<i
            x>>=1;j+=1
    return T
S=transpose(M)  # columns of A^128 as bit vectors over index i
# also stable row space
def span(vs):
    basis={}
    for r in vs:
        while r:
            p=r.bit_length()-1
            if p in basis: r^=basis[p]
            else: basis[p]=r;break
    return list(basis.values())
iota={}
for u in I:
    w=(4-u[0],-u[1])
    iota[idx[u]]=idx.get(w,-1)
ok=all(v>=0 for v in iota.values())
def act(x):
    r=0;j=0
    while x:
        if x&1: r|=1<<iota[j]
        x>>=1;j+=1
    return r
for name,vs in (("column",span(S)),("row",span(M))):
    d=len(vs)
    img=span([act(v)^v for v in vs])   # (iota+1)V
    fixed_dim=d-len(img)               # dim ker(iota+1) on V, if V iota-stable
    stable=len(span(vs+[act(v) for v in vs]))==d
    print(f"  {name} stable space: dim {d}, iota-stable {stable}, rank(iota+1) {len(img)}, dim fixed {fixed_dim}")
print("  iota permutes interior points:",ok)
