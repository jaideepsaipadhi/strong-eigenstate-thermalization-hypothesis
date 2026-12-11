import numpy as np, itertools, galois
k=int(__import__('sys').argv[1]); Q=2**k
GF=galois.GF(Q); f=GF.irreducible_poly  # over F2
fc=[int(c) for c in f.coeffs[::-1]]     # low->high, monic deg k
# Graeffe lift: f0 = lift; fhat(x^2) = (-1)^k f0(x) f0(-x) mod 4
def pmul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%4
    return r
f0=fc[:]; fm=[c*(-1)**i %4 for i,c in enumerate(f0)]
pr=pmul(f0,fm); fh=[((-1)**k*pr[2*i])%4 for i in range(k+1)]
assert fh[k]==1
def red(p):
    p=[x%4 for x in p]
    for d in range(len(p)-1,k-1,-1):
        c=p[d]
        if c:
            for i in range(k+1): p[d-k+i]=(p[d-k+i]-c*fh[i])%4
    return (p+[0]*k)[:k]
def gmul(a,b): return red(pmul(a,b))
def gpow(a,e):
    r=[1]+[0]*(k-1)
    while e:
        if e&1: r=gmul(r,a)
        a=gmul(a,a); e>>=1
    return r
# F_Q elements as ints (galois), coeffs low->high
def fvec(x): v=[int(c) for c in GF(x).vector()[::-1]]; return v
def teich(x): return gpow(fvec(x),Q) if x!=0 else [0]*k
# Tr4 = trace of mult matrix
def tr4(a):
    t=0
    for i in range(k):
        e=[0]*k; e[i]=1; t+=gmul(a,e)[i]
    return t%4
els=list(range(Q))
T={x:teich(x) for x in els}
trF=lambda x:int(np.array(GF(x).vector()).sum()%2) if False else int((lambda y: sum((y**(2**i) for i in range(k)),GF(0)))(GF(x)))
def P(g): # diag i^{Tr4(ghat a^2)}
    return np.diag([1j**tr4(gmul(T[g],gmul(T[a],T[a]))) for a in els])
Fm=np.array([[(-1)**trF(int(GF(a)*GF(b))) for b in els] for a in els])/np.sqrt(Q)
def S(l): M=np.zeros((Q,Q)); 
def Sop(l):
    M=np.zeros((Q,Q))
    for b in els: M[int(GF(l)*GF(b)),b]=1
    return M
def Wop(x,y):
    M=np.zeros((Q,Q),dtype=complex)
    for a in els: M[int(GF(a)+GF(x)),a]=(1j**trF(int(GF(x)*GF(y))))*(-1)**trF(int(GF(y)*GF(a)))
    return M
# pick theta in F_{Q^2} with theta+thetabar=1: x^2+x+n irreducible over F_Q; find n with Tr(n)=1
n=next(x for x in els if trF(x)==1)
# torus C: (a,b) with a(a+b)+n b^2=1
C=[(a,b) for a in els for b in els if int(GF(a)*(GF(a)+GF(b))+GF(n)*GF(b)**2)==1]
print("Q",Q,"|C|",len(C))
def UB(a,b):
    A,B=GF(a),GF(b); lam=B**-1; mu=A/B; mu2=(A+B)/B
    return Fm@P(int(mu))@Fm@Sop(int(lam))@P(int(mu2))@Fm
def gmat(a,b): return (a,b)
# group law on C: c=a+theta b; c*c' with theta^2=theta+n
def cmul(c1,c2):
    a,b=map(GF,c1); a2,b2=map(GF,c2)
    return (int(a*a2+GF(n)*b*b2), int(a*b2+b*a2+b*b2))
Cn=[c for c in C if c[1]!=0]
# homomorphism test
import random; random.seed(1); bad=0
for _ in range(6):
    c1,c2=random.sample(Cn,2); c3=cmul(c1,c2)
    if c3[1]==0: continue
    M=UB(*c1)@UB(*c2); N=UB(*c3)
    r=M.flatten()[np.argmax(np.abs(N.flatten()))]/N.flatten()[np.argmax(np.abs(N.flatten()))]
    bad+= not np.allclose(M, r*N)
print("Bruhat lift homomorphic (up to scalar) on samples:", bad==0)
# affine test of phase in tau0=(1+a)/b over F_Q
for (x0,y0) in [(1,0),(0,1),(1,1),(2,3)]:
    W=Wop(x0,y0); h=[];taus=[]
    for (a,b) in Cn:
        U=UB(a,b); r=np.trace(U@W)/np.trace(U); h.append(r); taus.append(int((GF(1)+GF(a))/GF(b)))
    h=np.array(h); base=h[0]; s=np.round(h/base,6)
    ok=False
    for g in els:
        pred=np.array([(-1)**(trF(int(GF(g)*GF(t)))^trF(int(GF(g)*GF(taus[0])))) for t in taus])
        if np.allclose(s,pred): ok=g;break
    print("v=",(x0,y0),"ratio values",set(np.round(s,3)),"affine in tau0 with g=",ok)
# check UB implements multiplication by c on labels: label (x,y) <-> x+theta y ; c*(x+theta y) = (a x + n b y) + theta(b x + (a+b) y)
okc=0;tot=0
for (a,b) in Cn[:4]:
    U=UB(a,b)
    for (x,y) in [(1,0),(0,1),(3,5)]:
        A,B=GF(a),GF(b);X,Y=GF(x%Q),GF(y%Q)
        x2=int(A*X+GF(n)*B*Y); y2=int(B*X+(A+B)*Y)
        L=U@Wop(x,y)@U.conj().T; R=Wop(x2,y2)
        i=np.argmax(np.abs(R.flatten())); r=L.flatten()[i]/R.flatten()[i]
        okc+=np.allclose(L,r*R); tot+=1
print("UB implements g:",okc,"/",tot)
# generator: element of C of order Q+1 with b!=0
def corder(c):
    e=(1,0);x=c
    for i in range(1,Q+2):
        e=cmul(e,c)
        if e==(1,0): return i
gen=next(c for c in Cn if corder(c)==Q+1)
Ug=UB(*gen); Uc=np.eye(Q); c=(1,0)
allW={(x,y):Wop(x,y) for x in els for y in els}
rows=[]
for j in range(1,Q+1):
    Uc=Uc@Ug; c=cmul(c,gen)
    if c[1]==0: continue
    D=Uc@UB(*c).conj().T
    found=None
    for (x,y),W in allW.items():
        i=np.argmax(np.abs(W.flatten())); r=D.flatten()[i]/W.flatten()[i]
        if abs(abs(r)-1)<1e-6 and np.allclose(D,r*W): found=(x,y);break
    a,b=c; tau0=int((GF(1)+GF(a))/GF(b))
    rows.append((tau0,found))
print(sorted(rows))
