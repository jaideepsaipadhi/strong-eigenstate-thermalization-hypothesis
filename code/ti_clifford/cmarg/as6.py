import sys
exec(open('as2.py').read().split("best=None")[0])
def lp(X,Y):
    o=set()
    for x in X:
        for y in Y:o^={x+y}
    return o
def g_of(v):
    v1,v2=v;i1={-j for j in v1};i2={-j for j in v2}
    c1=lp(i1,v2)^lp(i2,v1)
    # c0 = vbar^T J [[b,ab+1],[1,a]] v : J swaps -> rows: (vbar2, vbar1)
    Mv0=lp(b,v1)^lp(ab1,v2); Mv1=v1^lp(a,v2)
    c0=lp(i2,Mv0)^lp(i1,Mv1)
    return c0^lp(c1,tau)
rows=[]
keys=set();cl={}
for bits in range(1,1<<(2*W)):
    v=[{c for c in range(W) if bits>>(2*c)&1},{c for c in range(W) if bits>>(2*c+1)&1}]
    cl[bits]=(frozenset(g_of(v)),cls(form(v)))
ge=sorted(set().union(*[x[0] for x in cl.values()]));ce=sorted(set().union(*[x[1] for x in cl.values()]))
gi={e:i for i,e in enumerate(ge)};ci={e:i for i,e in enumerate(ce)}
def rk(vs):
    r=[]
    for v in vs:
        for x in r:v=min(v,v^x)
        if v:r.append(v)
    return len(r)
G=[sum(1<<gi[e] for e in g) for g,c in cl.values()];Cv=[sum(1<<ci[e] for e in c) for g,c in cl.values()]
sh=len(ge)
print("rank g",rk(G),"rank class",rk(Cv),"rank [g|class]",rk([(c<<sh)|g for g,c in zip(G,Cv)]))
