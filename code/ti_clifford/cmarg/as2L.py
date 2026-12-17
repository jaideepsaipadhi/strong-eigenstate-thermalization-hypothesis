import sys
def P(s):return {j for j,c in enumerate(s) if c=='1'}
a=P(sys.argv[1]);b=set(map(int,sys.argv[2].split(',')));W=int(sys.argv[3])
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
# formula for b = y + 1/y family: D_alpha = alpha + 1/alpha ; boundary bit unknown -> report classes of predicted chains
import galois
GF=galois.GF(2)
sh=-min(tau)
m=max(tau)+sh;tp=galois.Poly([1 if (m-i-sh) in tau else 0 for i in range(m+1)],field=GF)
facs,mults=tp.factors();print("tau (shifted) factor degs",[f.degree for f in facs],list(mults))
Fs=[]
for f in facs:
    if f.degree==1: G=galois.GF(2);al=G(int(f.coeffs[-1]))
    else: G=galois.GF(2**f.degree,irreducible_poly=f);al=G(2)
    if al==0: continue
    D=G(0)
    for e in tau:
        if e%2: D+=al**e
    Fs.append((G,al,D**-1))
def v2(n):
    n=abs(n);k=0
    while n%2==0:n//=2;k+=1
    return k
def lp2(X,Y):
    o=set()
    for x in X:
        for y in Y:o^={x+y}
    return o
def pred(v):
    v1,v2_=v;i1={-j for j in v1};i2={-j for j in v2_}
    c1=lp2(i1,v2_)^lp2(i2,v1)
    c0=lp2(i2,lp2(b,v1)^lp2(ab1,v2_))^lp2(i1,v1^lp2(a,v2_))
    for G,al,Di in Fs:
        r=G(0)
        for e in c0: r+=al**e
        r*=Di
        for n in c1:
            if n==0: continue
            s=G(0)
            for j in range(1,v2(n)+1): s+=Di**(2**j)
            r+=al**n*s
        if r!=0: return False
    return True
miss=fz=0;fzc=set();zeros=0
for bits in range(1,1<<(2*W)):
    v=[{c for c in range(W) if bits>>(2*c)&1},{c for c in range(W) if bits>>(2*c+1)&1}]
    z=not cls(form(v));p=pred(v);zeros+=z
    if z and not p: miss+=1
    if p and not z: fz+=1;fzc.add(cls(form(v)))
print("W",W,"class-zero",zeros,"missed",miss,"false-zero",fz,"distinct false-zero classes",len(fzc))

