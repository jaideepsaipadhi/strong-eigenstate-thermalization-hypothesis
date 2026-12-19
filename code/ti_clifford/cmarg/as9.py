import sys
W0=int(sys.argv[1])
sys.argv=['x','1001010011','0110',str(W0)]
exec(open('as7.py').read().split("for kpow")[0].replace("'0110','5'","'0110','"+str(W0)+"'"))
mod=tp;dm=9
data=[]
for bits in range(1,1<<(2*W)):
    v=[{c for c in range(W) if bits>>(2*c)&1},{c for c in range(W) if bits>>(2*c+1)&1}]
    g,c1=g_of(v);c=cls(form(v))
    rg=toP(g,40)%mod;rc=toP(c1,40)%mod;f=0
    for i,x in enumerate(rg.coeffs[::-1].tolist()): f|=int(x)<<i
    for i,x in enumerate(rc.coeffs[::-1].tolist()): f|=int(x)<<(dm+i)
    data.append((f,c))
ce=sorted(set().union(*[c for f,c in data]));ci={e:i for i,e in enumerate(ce)}
# gaussian elimination tracking: rows = (feat | class<<18)
rows=[]
for f,c in data:
    x=f|(sum(1<<ci[e] for e in c)<<18)
    for r in rows: x=min(x,x^r)
    if x: rows.append(x)
featrank=len([1 for r in rows if r&((1<<18)-1)])
print("W",W,"joint rank",len(rows),"rows with nonzero feat",featrank)
# kernel: combos with class part 0 but feat nonzero -> need basis of span; compute subspace K = {feat : exists combination with class 0}
# reduce with class bits as pivot priority: reorder bits so class bits are high -> rows with zero class part after elimination
rows2=[]
for f,c in data:
    x=(f<<20)|sum(1<<ci[e] for e in c)   # class in low bits... want eliminate class first: put class HIGH
    x=f|(sum(1<<ci[e] for e in c)<<18)
    for r in rows2:
        if x ^ r < x: x^=r
    if x: rows2.append(x)
rows2.sort(reverse=True)
K=[r for r in rows2 if r>>18==0]
print("kernel dim within span",len(K),"(class=0 combos)")
# test closure under multiplication by y mod tau on each half
def mul_y(f):
    out=0
    for half in (0,1):
        h=(f>>(9*half))&511
        h<<=1
        if h>>9&1: h^=sum(1<<e for e in tau if e<9)  # y^9 = tau - y^9 terms
        h&=511;out|=h<<(9*half)
    return out
span=[r & ((1<<18)-1) for r in rows2]
def inspan(x,B):
    for b in sorted(B,reverse=True):
        x=min(x,x^b)
    return x==0
# reduce basis properly
def basis(vs):
    r=[]
    for v in vs:
        for x in r:v=min(v,v^x)
        if v:r.append(v)
    return r
KB=basis(K);SB=basis([f for f,c in data])
cnt_in_span=sum(1 for k in KB if inspan(mul_y(k),SB));cnt_in_K=sum(1 for k in KB if inspan(mul_y(k),KB))
print("feature span",len(SB),"| y*kernel vectors in feature span:",cnt_in_span,"/",len(KB),"| in kernel:",cnt_in_K)
