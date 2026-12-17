# shortest chain via exact formula (no Cartier). args: a b Wmax
import sys,galois
AA,BB,WM=sys.argv[1],sys.argv[2],int(sys.argv[3])
P=lambda s:{j for j,c in enumerate(s) if c=='1'}
a,b=P(AA),P(BB)
def lp(X,Y):
    o=set()
    for x in X:
        for y in Y:o^={x+y}
    return o
tau=a^b;ab1=lp(a,b)^{0}
GF=galois.GF(2)
m=max(tau);tp=galois.Poly([1 if (m-i) in tau else 0 for i in range(m+1)],field=GF)
facs,mults=tp.factors()
assert all(x==1 for x in mults) and (0 in tau)
Fs=[]
for f in facs:
    if f.degree==1: G=galois.GF(2);al=G(int(f.coeffs[-1]))
    else: G=galois.GF(2**f.degree,irreducible_poly=f);al=G(2)
    tv=G(0)
    for i,c in enumerate(tp.derivative().coeffs[::-1].tolist()):
        if c: tv+=al**i
    D=al*tv;Fs.append((G,al,D**-1))
def v2(n):
    n=abs(n);k=0
    while n%2==0:n//=2;k+=1
    return k
def chain(v1,v2_):
    i1={-j for j in v1};i2={-j for j in v2_}
    c1=lp(i1,v2_)^lp(i2,v1)
    if 0 in c1: return False
    c0=lp(i2,lp(b,v1)^lp(ab1,v2_))^lp(i1,v1^lp(a,v2_))
    for G,al,Di in Fs:
        r=G(0)
        for e in c0: r+=al**e
        r*=Di
        for n in c1:
            s=G(0)
            for j in range(1,v2(n)+1): s+=Di**(2**j)
            r+=al**n*s
        if r!=0: return False
    return True
print("deg tau",m,"factors",[f.degree for f in facs])
for W in range(1,WM+1):
    cnt=0
    for bits in range(1,1<<(2*W)):
        if not(bits&3) or not(bits>>(2*(W-1))&3): continue   # exact width W
        v1={c for c in range(W) if bits>>(2*c)&1};v2_={c for c in range(W) if bits>>(2*c+1)&1}
        if chain(v1,v2_): cnt+=1
    print(" width",W,"chains",cnt,flush=True)
    if cnt: break
