import sys
sys.argv=['x','1001010011','0110','5']
src=open('as6.py').read().split("rows=[]")[0].replace("return c0^lp(c1,tau)","return c0^lp(c1,tau),c1")
exec(src)
import galois
GF=galois.GF(2)
def toP(S,sh):
    if not S: return galois.Poly([0],field=GF)
    S={e+sh for e in S};m=max(S);return galois.Poly([1 if (m-i) in S else 0 for i in range(m+1)],field=GF)
tp=toP(tau,0)
def rk(vs):
    r=[]
    for v in vs:
        for x in r:v=min(v,v^x)
        if v:r.append(v)
    return len(r)
for kpow in (1,2,3):
    mod=tp**kpow;dm=mod.degree
    feats=[];cvs=[]
    allc={}
    data=[]
    for bits in range(1,1<<(2*W)):
        v=[{c for c in range(W) if bits>>(2*c)&1},{c for c in range(W) if bits>>(2*c+1)&1}]
        g,c1=g_of(v);c=cls(form(v))
        # shift Laurent by +40 to make polynomial; mod uses y^40 unit -> fine (y invertible mod tau since tau(0)=1)
        rg=toP(g,40)%mod;rc=toP(c1,40)%mod
        f=0
        for i,x in enumerate(rg.coeffs[::-1].tolist()): f|=int(x)<<i
        for i,x in enumerate(rc.coeffs[::-1].tolist()): f|=int(x)<<(dm+i)
        data.append((f,c))
    ce=sorted(set().union(*[c for f,c in data]));ci={e:i for i,e in enumerate(ce)}
    F=[f for f,c in data];Cc=[sum(1<<ci[e] for e in c) for f,c in data]
    print("tau^%d:"%kpow,"rank feats",rk(F),"rank class",rk(Cc),"rank joint",rk([(c<<(2*dm))|f for f,c in zip(F,Cc)]))
mod=tp;dm=mod.degree
cands={"g(1)":lambda g,c:len(g)%2,"c1(1)":lambda g,c:len(c)%2,"g0":lambda g,c:int(0 in g),"c0":lambda g,c:int(0 in c),
 "g_even":lambda g,c:sum(1 for e in g if e%2==0)%2,"c_even":lambda g,c:sum(1 for e in c if e%2==0)%2}
base=[];cl_=[]
for bits in range(1,1<<(2*W)):
    v=[{c for c in range(W) if bits>>(2*c)&1},{c for c in range(W) if bits>>(2*c+1)&1}]
    g,c1=g_of(v);c=cls(form(v))
    rg=toP(g,40)%mod;rc=toP(c1,40)%mod;f=0
    for i,x in enumerate(rg.coeffs[::-1].tolist()): f|=int(x)<<i
    for i,x in enumerate(rc.coeffs[::-1].tolist()): f|=int(x)<<(dm+i)
    base.append((f,g,c1,c))
ce=sorted(set().union(*[x[3] for x in base]));ci={e:i for i,e in enumerate(ce)}
for name,fn in cands.items():
    F=[f|(fn(g,c1)<<(2*dm)) for f,g,c1,c in base];Cc=[sum(1<<ci[e] for e in c) for *_,c in base]
    print(name,rk(F),rk([(cc<<(2*dm+1))|ff for ff,cc in zip(F,Cc)]))
