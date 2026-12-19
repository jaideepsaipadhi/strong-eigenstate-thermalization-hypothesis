# Artin-Schreier family test: toric Cartier class of t*q_v vs prediction a | p(y)*rev(p)(y)
import sys,itertools
A=[int(c) for c in sys.argv[1]]  # coeffs of a, low->high, exponents 0..n
W=int(sys.argv[2])
a={j for j,c in enumerate(A) if c}
chi={(2,0)}|{(0,0)}|{(1,j) for j in a}     # t^2 + a t + 1
def C(F):  # F: set of (i,j) monomials of log form numerator; C(w_u)=sum_v chi_{2v-u} w_v
    out={}
    for (i,j) in F:
        for (ci,cj) in chi:
            si,sj=i+ci,j+cj
            if si%2==0 and sj%2==0:
                k=(si//2,sj//2);out[k]=out.get(k,0)^1
    return {k for k,b in out.items() if b}
def mulset(X,Y):
    o={}
    for x in X:
        for y in Y:
            k=(x[0]+y[0],x[1]+y[1]);o[k]=o.get(k,0)^1
    return {k for k,b in o.items() if b}
adj=[[{(1,0)},{(0,0)}],[{(0,0)},{(1,0)}|{(0,j) for j in a}]]
J=[[0,1],[1,0]]
def form(v1,v2): # v_i: sets of y-exponents
    vy=[{(0,j) for j in v1},{(0,j) for j in v2}]
    vi=[{(0,-j) for j in v1},{(0,-j) for j in v2}]
    tot=set()
    for i in range(2):
        for k in range(2):
            if not J[i][k]: continue
            for l in range(2):
                tot^=mulset(mulset(vi[i],adj[k][l]),vy[l])
    return mulset(tot,{(1,0)})
def cls(F,steps=40):
    for _ in range(steps): F=C(F)
    return frozenset(F)
res={}
zero=0;pred=0;both=0;nonz=0
from functools import reduce
def polymod_div(p):  # does a divide p (p set of exps >=0)?
    p=set(p);n=max(a)
    while p and max(p)>=n:
        m=max(p);p^={m-n+j for j in a}
    return not p
for bits in range(1,1<<(2*W)):
    v1={c for c in range(W) if bits>>(2*c)&1};v2={c for c in range(W) if bits>>(2*c+1)&1}
    c=cls(form(v1,v2))
    p=v1^v2
    if p: 
        d=max(p);rp={d-e for e in p}
        prod=set()
        for x in p:
            for y in rp: prod^={x+y}
        pr=polymod_div(prod)
    else: pr=True
    res[c]=res.get(c,0)+1
    z=(len(c)==0);zero+=z;pred+=pr;both+=z and pr
print("distinct classes",len(res),"| class=0:",zero,"| predicted a|p*rev(p):",pred,"| both:",both)
big=sorted(res.items(),key=lambda x:-x[1])[:3];print("most common class sizes",[(len(k),n) for k,n in big])
# diagnostics: is class quadratic? linear span dim; zeros structure
cl={}
for bits in range(1,1<<(2*W)):
    v1={c for c in range(W) if bits>>(2*c)&1};v2={c for c in range(W) if bits>>(2*c+1)&1}
    cl[bits]=cls(form(v1,v2))
allk=sorted(set().union(*cl.values()));ix={k:i for i,k in enumerate(allk)}
vec=lambda s:sum(1<<ix[k] for k in s)
def rank(vs):
    r=[]
    for v in vs:
        for x in r:v=min(v,v^x)
        if v:r.append(v)
    return len(r)
print("class span dim",rank([vec(c) for c in cl.values()]),"coords",len(allk))
# quadraticity: Q(x+y)+Q(x)+Q(y) bilinear check on random triples
import random
bad=0
for _ in range(300):
    x,y,z=[random.randrange(1,1<<(2*W)) for _ in range(3)]
    if len({x,y,z,x^y,x^z,y^z,x^y^z})<7 or 0 in (x^y,x^z,y^z,x^y^z):continue
    Q=lambda b:vec(cl[b]) if b else 0
    if Q(x^y^z)^Q(x^y)^Q(x^z)^Q(y^z)^Q(x)^Q(y)^Q(z): bad+=1
print("cubic-derivative nonzero (should be 0 if quadratic):",bad)
zs=[b for b,c in cl.items() if not c][:12]
print("some zero strings (v1|v2 hex, cell bits interleaved):",[hex(b) for b in zs])
