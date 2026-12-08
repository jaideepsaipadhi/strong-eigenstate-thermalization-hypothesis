# necessary condition for vdC: S(v) meets every finite-index sublattice of Z^2
import numpy as np, random
OFF=500
def lp(d):
    a=np.zeros(2*OFF+1,np.int64)
    for e in d: a[e+OFF]^=1
    return a
def mulp(a,b): return (np.convolve(a,b)%2)[OFF:OFF+2*OFF+1]
t=lp([-1,0,1])
def Sset(q0,q1,K):
    a=[lp([]),lp([0])];S=[]
    for k in range(1,K+1):
        b=(mulp(a[k],q1)+mulp(a[k-1],q0))%2
        S+= [(d-OFF,k) for d in np.nonzero(b)[0]]
        a.append((mulp(t,a[-1])+a[-2])%2)
    return S
def B(v,w): x,z=v;x2,z2=w; return ((np.convolve(x,z2[::-1])+np.convolve(z,x2[::-1]))%2)[OFF:3*OFF+1]
s1=t; s=lp([-1,1])
def M(v): x,z=v; return ((x+z)%2,(mulp(s1,x)+mulp(s,z))%2)
random.seed(5)
vs={'Z':(lp([]),lp([0])),'X':(lp([0]),lp([])),'Y':(lp([0]),lp([0]))}
for i in range(6): vs['r%d'%i]=(lp([e for e in range(5) if random.random()<.5]),lp([e for e in range(5) if random.random()<.5]))
for name,v in vs.items():
    if not v[0].any() and not v[1].any(): continue
    S=Sset(B(v,v),B(v,M(v)),240); miss=[]
    for m in range(2,25):
        for a in range(1,m+1):
            if m%a: continue
            c=m//a
            for b in range(c):   # lattice basis (a,0),(b,c) in (d,k): (d,k) in L iff c|k and a | d - b*k/c
                if not any(k%c==0 and (d-b*(k//c))%a==0 for d,k in S): miss.append((a,b,c))
    print(name,'missed sublattices (d-index a, shear b, k-index c):',miss[:8],len(miss))
def show(v):
    x,z=v; return ''.join({(0,0):'I',(1,0):'X',(0,1):'Z',(1,1):'Y'}[(int(x[i]),int(z[i]))] for i in range(OFF-1,OFF+6))
for n in ['r2','r3']: v=vs[n]; print(n,show(v),'q0',np.nonzero(B(v,v))[0]-OFF,'q1',np.nonzero(B(v,M(v)))[0]-OFF)
