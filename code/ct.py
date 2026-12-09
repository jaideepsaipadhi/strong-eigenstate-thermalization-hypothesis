import numpy as np, random
OFF=200
def lp(d):
    a=np.zeros(2*OFF+1,np.int64)
    for e in d: a[e+OFF]^=1
    return a
def mul(a,b): return (np.convolve(a,b)%2)[OFF:OFF+2*OFF+1]
t=lp([-1,0,1]); s=lp([-1,1])
def M(v): x,z=v; return ((x+z)%2,(mul(t,x)+mul(s,z))%2)
def phi(v): 
    out=[]
    for a in v:
        b=np.zeros_like(a); idx=np.nonzero(a)[0]-OFF
        for e in idx: b[2*e+OFF]^=1
        out.append(b)
    return tuple(out)
def P(v): x,z=v; return (mul(t,x)%2,(mul(t,x)+z)%2)
def Psi(v): return P(phi(v))
def comm(v,w): return int((v[0]@w[1]+v[1]@w[0])%2)
def sh(v,k): return (np.roll(v[0],k),np.roll(v[1],k))
random.seed(0); bad=0; badc=0
for _ in range(200):
    v=(lp([e for e in range(-3,4) if random.random()<.5]),lp([e for e in range(-3,4) if random.random()<.5]))
    w=(lp([e for e in range(-3,4) if random.random()<.5]),lp([e for e in range(-3,4) if random.random()<.5]))
    a=M(M(Psi(v))); b=Psi(M(v))
    bad+= not (np.array_equal(a[0],b[0]) and np.array_equal(a[1],b[1]))
    for k in range(-6,7): badc+= comm(Psi(v),Psi(sh(w,k)))!=comm(v,sh(w,k))
print('intertwining failures',bad,'symplectic failures',badc)
