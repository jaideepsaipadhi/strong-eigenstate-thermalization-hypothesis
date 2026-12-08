# check: commutation poly b_k(u)=B(v,M^k v) equals a_k q1 + a_{k-1} q0, a_k Fibonacci polys in t=1+u+1/u
import numpy as np, random
OFF=300
def lp(d):
    a=np.zeros(2*OFF+1,np.int64)
    for e in d: a[e+OFF]^=1
    return a
def mulp(a,b): return (np.convolve(a,b)%2)[OFF:OFF+2*OFF+1]
s1=lp([-1,0,1]); s=lp([-1,1]); t=s1
def M(v): x,z=v; return ((x+z)%2,(mulp(s1,x)+mulp(s,z))%2)
def B(v,w): x,z=v;x2,z2=w; return ((np.convolve(x,z2[::-1])+np.convolve(z,x2[::-1]))%2)[OFF:3*OFF+1]
random.seed(3); bad=0
for trial in range(20):
    v=(lp([e for e in range(-3,4) if random.random()<.5]),lp([e for e in range(-3,4) if random.random()<.5]))
    q0=B(v,v); q1=B(v,M(v)); a=[lp([]),lp([0])]
    w=v
    for k in range(1,60):
        w=M(w); a.append((mulp(t,a[-1])+a[-2])%2)
        if not np.array_equal(B(v,w),(mulp(a[k],q1)+mulp(a[k-1],q0))%2): bad+=1
print('mismatches',bad)
