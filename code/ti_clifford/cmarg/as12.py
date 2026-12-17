import sys
AA,BB,W0=sys.argv[1],sys.argv[2],int(sys.argv[3])
sys.argv=['x',AA,BB,str(W0)]
exec(open('as7.py').read().split("for kpow")[0].replace("'1001010011','0110','5'","'"+AA+"','"+BB+"','"+str(W0)+"'"))
facs,mults=tp.factors()
print('factor degs',[f.degree for f in facs],'mults',list(mults))
Fs=[]
for f in facs:
    if f.degree==1:
        G=galois.GF(2);al=G(int(f.coeffs[-1]))   # root of y+c
    else:
        G=galois.GF(2**f.degree,irreducible_poly=f);al=G(2)
    tdp=tp.derivative()
    tv=G(0)
    for i,c in enumerate(tdp.coeffs[::-1].tolist()):
        if c: tv+=al**i
    Fs.append((G,al,al*tv))
def v2(n):
    n=abs(n);k=0
    while n%2==0:n//=2;k+=1
    return k
def I(g,c1,G,al,D):
    Di=D**-1
    r=G(0)
    for e in c1: r+=al**e
    r*=Di
    for n in g:
        if n==0: continue
        s=G(0)
        for j in range(1,v2(n)+1): s+=Di**(2**j)
        r+=al**n*s
    return r
agree=fp=fn=0;tot=0
for bits in range(1,1<<(2*W)):
    v=[{c for c in range(W) if bits>>(2*c)&1},{c for c in range(W) if bits>>(2*c+1)&1}]
    g,c1=g_of(v);z=not cls(form(v));c0=g^lp(c1,tau)
    pred=all(I(c1,c0,G,al,D)==0 for G,al,D in Fs) and (0 not in c1)
    tot+=1;agree+=pred==z;fp+=pred and not z;fn+=z and not pred
print("W",W,"agree",agree,"/",tot,"false-zero",fp,"missed",fn)
fz=set();zcount=0
for bits in range(1,1<<(2*W)):
    v=[{c for c in range(W) if bits>>(2*c)&1},{c for c in range(W) if bits>>(2*c+1)&1}]
    g,c1=g_of(v);c=cls(form(v));c0=g^lp(c1,tau)
    pred=all(I(c1,c0,G,al,D)==0 for G,al,D in Fs) and (0 not in c1)
    if pred and c: fz.add(c)
print("distinct classes among false zeros:",len(fz),[sorted(x) for x in fz])
