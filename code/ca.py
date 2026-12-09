import sys
# F2 Laurent polys as Python ints with offset O (bit i <-> u^(i-O))
O=4096; D=int(sys.argv[1])
def sh(p,k): return p<<k if k>=0 else p>>(-k)
def S(p): return sh(p,1)^sh(p,-1)
def step(x,z): return x^z, x^S(x)^S(z)
x,z=0,1<<O; xs=[x]; zs=[z]
for t in range(D): x,z=step(x,z); xs.append(x); zs.append(z)
L=[bin(xs[t]|zs[t]).count('1') for t in range(D+1)]
def bit(p,j): return (p>>(j+O))&1
Ninc=[]
for d in range(1,min(D,41)):
    n=0
    for t in range(d):  # deviation applied during step t+1, sites branching at pre-step state t
        b=(xs[t]^zs[t])  # X or Z but not Y
        for i in range(b.bit_length()):
            if b>>i&1:
                j=i-O; n+=bit(xs[d-t-1],-j)
    Ninc.append(n)
print('len:',L[:41]); print('Ninc:',Ninc)
import math
for k in range(4,int(math.log2(D))+1):
    T=2**k; print(T, L[T], L[T-1], sum(L[:T])/T, round(math.log(sum(L[:T])/T)/math.log(T),3))
def N(d):
    n=0
    for t in range(d):
        b=xs[t]^zs[t]; e=xs[d-t-1]; i=b
        while i:
            lb=i&-i; k=lb.bit_length()-1; n+=bit(e,-(k-O)); i^=lb
    return n
import random
for k in range(6,12):
    T=2**k; vals=[N(d) for d in random.sample(range(T//2,T),20)]
    print(T,N(T),N(T-1),min(vals),round(sum(vals)/20,1), round(math.log(sum(vals)/20)/math.log(0.75*T),3))
