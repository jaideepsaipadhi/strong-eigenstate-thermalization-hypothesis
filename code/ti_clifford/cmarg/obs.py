# observability system: observables [y^0](X c1 + Y c0), (X,Y) in orbit of (1,0) under
#  T0: (X,Y)->((X+Y)^2, tau*Y^2),  T1: (X,Y)->(tau*X^2, (X+Y)^2), truncated to window [-D,D]
import sys,itertools
exec(open('/tmp/l3.py').read().split("random.seed(7)")[0])
A=set(map(int,sys.argv[1].split(',')));b={1,-2};W=int(sys.argv[2])
tau=A^b;D=4*W+12
def sq(S): return frozenset(2*e for e in S if abs(2*e)<=D)
def mul(S,T):
    o=set()
    for x in S:
        for y in T:
            if abs(x+y)<=D:o^={x+y}
    return frozenset(o)
def add(S,T): return frozenset(set(S)^set(T))
start=(frozenset({0}),frozenset())
seen={start};todo=[start]
while todo:
    X,Y=todo.pop()
    for n in (( sq(add(X,Y)), mul(tau,sq(Y)) ), ( mul(tau,sq(X)), sq(add(X,Y)) )):
        if n not in seen: seen.add(n);todo.append(n)
print("orbit size",len(seen))
# observables as functionals on (c1,c0): [y^0](X c1+Y c0) = sum_e X[e]c1[-e] + Y[e]c0[-e]
def vec(X,Y):
    v=0
    for e in X: v|=1<<(e+D)
    for e in Y: v|=1<<(e+D+2*D+1)
    return v
basis=[]
for X,Y in seen:
    v=vec(X,Y)
    for r in basis: v=min(v,v^r)
    if v: basis.append(v)
print("observable span dim",len(basis))
ab1=lp(A,b)^{0}
def obsv(v1,w2):
    i1={-j for j in v1};i2={-j for j in w2}
    c1=lp(i1,w2)^lp(i2,v1)
    c0=lp(i2,lp(b,v1)^lp(ab1,w2))^lp(i1,v1^lp(A,w2))
    u=0
    for e in c1: u|=1<<(-e+D)
    for e in c0: u|=1<<(-e+D+2*D+1)
    return all(bin(u&r).count('1')%2==0 for r in basis)
import galois
GF=galois.GF(2)
def ap(S,M=60):
    S={e+M for e in S};m=max(S)
    return galois.Poly([1 if (m-i) in S else 0 for i in range(m+1)],field=GF)
T=ap(tau,-min(tau))
agree=dis=0;nch=0
for bits in range(1,1<<(2*W)):
    v1={k for k in range(W) if bits>>(2*k)&1};w2={k for k in range(W) if bits>>(2*k+1)&1}
    o=obsv(v1,w2);r=R(v1,w2);f=(not r) or (ap(r)%T==0)
    nch+=o; agree+=(o==f); dis+=(o!=f)
print("W",W,"observability-chains",nch,"| agree with tau|R_v:",agree,"disagree",dis)
