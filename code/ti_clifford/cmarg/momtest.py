# Self-contained: family a=A(y^2) (exps given), b=y+y^-2. Chains via tau|R_v; tau-moments of (c0,c1).
import sys
aexp=set(map(int,sys.argv[1].split(',')));W=int(sys.argv[2]);E=int(sys.argv[3]) if len(sys.argv)>3 else 30
b={1,-2}
def lp(X,Y):
    o=set()
    for x in X:
        for y in Y:o^={x+y}
    return o
tau=aexp^b; ab1=lp(aexp,b)^{0}
def v2(n):
    n=abs(n);k=0
    while n%2==0:n//=2;k+=1
    return k
def cc(v1,w2):
    i1={-j for j in v1};i2={-j for j in w2}
    c1=lp(i1,w2)^lp(i2,v1)
    c0=lp(i2,lp(b,v1)^lp(ab1,w2))^lp(i1,v1^lp(aexp,w2))
    return c1,c0
def R(c1,c0):
    r={e-1 for e in c0}
    for n in c1:
        if n==0: continue
        for j in range(1,v2(n)+1): r^={n-2**j}
    return r
def divisible(r,t):  # Laurent r divisible by Laurent t (t has unit lowest/highest terms)
    if not r: return True
    m=min(t);T={e-m for e in t};dT=max(T)
    p={e-min(r) for e in r}
    while p and max(p)>=dT:
        h=max(p);p^={h-dT+e for e in T}
    return not p
# tau^e window [-WW,WW] exactly: compute full Laurent powers (small e)
TP=[{0}]
for e in range(1,E+1): TP.append(lp(TP[-1],tau))
def mom(g,e): return len({x for x in g if -x in TP[e]})%2
chv=set();nch=set();nc=0;tot=0
for bits in range(1,1<<(2*W)):
    v1={k for k in range(W) if bits>>(2*k)&1};w2={k for k in range(W) if bits>>(2*k+1)&1}
    c1,c0=cc(v1,w2);ch=divisible(R(c1,c0),tau)
    vec=tuple(mom(c0,e) for e in range(E+1))+tuple(mom(c1,e) for e in range(E+1))
    (chv if ch else nch).add(vec);nc+=ch;tot+=1
print("a",sorted(aexp),"W",W,"strings",tot,"chains",nc,"| distinct chain moment-vectors",len(chv),"| overlap with non-chains",len(chv&nch),"| zero vector among chains:",tuple([0]*(2*E+2)) in chv)
import numpy as np, galois
G2=galois.GF(2)
m0=min(tau);T={e-m0 for e in tau};dT=max(T)
def rem(r):
    if not r: return [0]*dT
    p={e-min(r)+ (min(r)-0) for e in r}
    # reduce Laurent r modulo tau with consistent shift: multiply by y^S, S large even
    S=200;p={e+S for e in r}
    while p and max(p)>=dT:
        h=max(p);p^={h-dT+e for e in T}
    return [1 if i in p else 0 for i in range(dT)]
Mrows=[];Rrows=[]
for bits in range(1,1<<(2*W)):
    v1={k for k in range(W) if bits>>(2*k)&1};w2={k for k in range(W) if bits>>(2*k+1)&1}
    c1,c0=cc(v1,w2)
    Mrows.append([mom(c0,e) for e in range(E+1)]+[mom(c1,e) for e in range(E+1)])
    Rrows.append(rem(R(c1,c0)))
Mm=np.array(Mrows);Rm_=np.array(Rrows)
r1=np.linalg.matrix_rank(G2(Mm));r2=np.linalg.matrix_rank(G2(np.hstack([Mm,Rm_])));r3=np.linalg.matrix_rank(G2(Rm_))
print("rank moments",r1,"| rank R-mod-tau",r3,"| rank joint",r2,"=> R mod tau in moment span:",r2==r1)
