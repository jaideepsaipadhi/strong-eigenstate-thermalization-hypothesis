import sys
def P(s):return {j for j,c in enumerate(s) if c=='1'}
a=P(sys.argv[1]);b=P(sys.argv[2]);W=int(sys.argv[3])
def pm(X,Y):
    o=set()
    for x in X:
        for y in Y:o^={x+y}
    return o
ab1=pm(a,b)^{0}
tau=a^b
chi={(2,0),(0,0)}|{(1,j) for j in tau}
def C(F):
    out={}
    for (i,j) in F:
        for (ci,cj) in chi:
            si,sj=i+ci,j+cj
            if si%2==0 and sj%2==0:k=(si//2,sj//2);out[k]=out.get(k,0)^1
    return {k for k,v in out.items() if v}
def ms(X,Y):
    o={}
    for x in X:
        for y in Y:k=(x[0]+y[0],x[1]+y[1]);o[k]=o.get(k,0)^1
    return {k for k,v in o.items() if v}
T=lambda S:{(0,j) for j in S}
adj=[[{(1,0)}|T(b),T(ab1)],[T({0}),{(1,0)}|T(a)]]
J=[[0,1],[1,0]]
def form(v):
    vy=[T(x) for x in v];vi=[T({-j for j in x}) for x in v];tot=set()
    for i in range(2):
        for k in range(2):
            if J[i][k]:
                for l in range(2):tot^=ms(ms(vi[i],adj[k][l]),vy[l])
    return ms(tot,{(1,0)})
def cls(F):
    for _ in range(40):F=C(F)
    return frozenset(F)
best=None;zeros=0;classes=set()
for bits in range(1,1<<(2*W)):
    v=[{c for c in range(W) if bits>>(2*c)&1},{c for c in range(W) if bits>>(2*c+1)&1}]
    c=cls(form(v));classes.add(c)
    if not c:
        zeros+=1;cells=[x for x in v[0]|v[1]];w=max(cells)-min(cells)+1
        if best is None or w<best[0]:best=(w,hex(bits))
print("tau deg",max(tau),"| classes",len(classes),"| zeros",zeros,"/",(1<<2*W)-1,"| shortest zero string width",best)
# prediction: zero <=> for each irreducible factor f of tau: f | L(y) or f | rev-type L'(1/y)
import galois
GF=galois.GF(2)
def toP(S):
    if not S: return galois.Poly([0],field=GF)
    m=max(S);return galois.Poly([1 if (m-i) in S else 0 for i in range(m+1)],field=GF)
tp=toP(tau);fac=tp.factors()[0]
print("tau factors degs",[f.degree for f in fac])
A1=toP(a)+galois.Poly([1],field=GF)
agree=0;tot=0;dis=[]
for bits in range(1,1<<(2*W)):
    v=[{c for c in range(W) if bits>>(2*c)&1},{c for c in range(W) if bits>>(2*c+1)&1}]
    z=not cls(form(v))
    L=toP(v[0])+A1*toP(v[1])                 # l(alpha)=v1+(1+a)v2
    # l'(1/alpha) = (1+a(alpha)) v2(1/alpha) + v1(1/alpha); multiply by alpha^K: use reversal with shift
    K=W
    R1=toP({K-j for j in v[1]}) ; R0=toP({K-j for j in v[0]})
    Lp=A1*R1+R0
    pred=all((L%f==0) or (Lp%f==0) for f in fac)
    agree+= (pred==z);tot+=1
    if pred!=z and tot<2000: dis.append((hex(bits),pred,z))
print("prediction agrees on",agree,"/",tot)
print("disagreements (bits,pred,actual):",dis[:16])
