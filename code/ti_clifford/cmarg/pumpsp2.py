# pump functionals for the Sp2 family: c_v(m) = [y^0] B_m(v), B_m = (c0 T_m + c1 T_{m+1})/tau, T_m = theta^m + theta^-m
import sys
AA,BB,W=sys.argv[1],sys.argv[2],int(sys.argv[3])
P=lambda s:{j for j,c in enumerate(s) if c=='1'}
a,b=P(AA),P(BB)
def lp(X,Y):
    o=set()
    for x in X:
        for y in Y:o^={x+y}
    return o
tau=a^b;ab1=lp(a,b)^{0}
K=4*W+2*max(a|b|{0})+8   # truncation
MASK=(1<<K)-1
def pm(x,y):  # poly mult mod y^K, ints as bitsets
    r=0
    while y:
        if y&1:r^=x
        x=(x<<1)&MASK;y>>=1
    return r
TAU=sum(1<<e for e in tau)
def matmul(A,B):
    return [[pm(A[0][0],B[0][0])^pm(A[0][1],B[1][0]),pm(A[0][0],B[0][1])^pm(A[0][1],B[1][1])],
            [pm(A[1][0],B[0][0])^pm(A[1][1],B[1][0]),pm(A[1][0],B[0][1])^pm(A[1][1],B[1][1])]]
def Tpair(m):  # returns (T_m, T_{m+1}) mod y^K
    R=[[1,0],[0,1]];Bm=[[TAU,1],[1,0]];e=m
    while e:
        if e&1:R=matmul(R,Bm)
        Bm=matmul(Bm,Bm);e>>=1
    # [T_{m+1},T_m]^T = R [T_1,T_0]^T = R [tau,0]
    return pm(R[1][0],TAU),pm(R[0][0],TAU)
# tau^{-1} series mod y^K (tau(0)=1)
def inv(f):
    g=1
    for _ in range(8):
        g=pm(g,(pm(f,g)^1)^0) ^ 0 if False else g
    # simple long division
    g=0;r=1
    for i in range(K):
        if (r>>i)&1:
            g|=1<<i; r^=(f<<i)&MASK
    return g
TINV=inv(TAU)
SH=2*W+4
def cv(v1,v2,Tm,Tm1):
    i1={-j for j in v1};i2={-j for j in v2}
    c1=lp(i1,v2)^lp(i2,v1)
    c0=lp(i2,lp(b,v1)^lp(ab1,v2))^lp(i1,v1^lp(a,v2))
    C0=sum(1<<(e+SH) for e in c0);C1=sum(1<<(e+SH) for e in c1)
    f=pm(C0,Tm)^pm(C1,Tm1)
    return (pm(f,TINV)>>SH)&1
strings=[]
for bits in range(1,1<<(2*W)):
    strings.append(({c for c in range(W) if bits>>(2*c)&1},{c for c in range(W) if bits>>(2*c+1)&1}))
# functionals for many m: m = a*(2^L-1)*2^i
ms=set()
for L in (4,6,8,12,24):
    for A in range(1,40):
        for i in range(0,3): ms.add(A*((1<<L)-1)<<(i*L))
ms=sorted(ms)
T={m:Tpair(m) for m in ms}
sig={}
for v in strings:
    s=0
    for k,m in enumerate(ms):
        if cv(v[0],v[1],*T[m]): s|=1<<k
    sig[(frozenset(v[0]),frozenset(v[1]))]=s
zero=sum(1 for s in sig.values() if s==0)
print("functionals",len(ms),"| strings",len(strings),"| strings with ALL pump functionals 0:",zero)
import pickle;pickle.dump(sig,open('/tmp/sig.pkl','wb'))
