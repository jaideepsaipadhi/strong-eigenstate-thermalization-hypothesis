import numpy as np, random
OFF=700
def lp(d):
    a=np.zeros(2*OFF+1,np.int64)
    for e in d: a[e+OFF]^=1
    return a
def mulp(a,b): return (np.convolve(a,b)%2)[OFF:OFF+2*OFF+1]
s1=lp([-1,0,1]); s=lp([-1,1])
def M(v): x,z=v; return ((x+z)%2,(mulp(s1,x)+mulp(s,z))%2)
def sh(v,p): return (np.roll(v[0],p),np.roll(v[1],p))
def comm(v,w): return int((v[0]@w[1]+v[1]@w[0])%2)
def seq(v,p,q,J):
    out=[];w=v
    for j in range(1,J+1):
        for _ in range(q): w=M(w)
        w=sh(w,p); out.append(comm(v,w))
    return out
random.seed(1)
vs={'X':(lp([0]),lp([])),'Z':(lp([]),lp([0])),'Y':(lp([0]),lp([0]))}
for i in range(4):
    vs['r%d'%i]=(lp([e for e in range(4) if random.random()<.5]),lp([e for e in range(4) if random.random()<.5]))
for name,v in vs.items():
    for (p,q) in [(-1,1),(1,1),(0,1),(-2,1),(0,2)]:
        c=seq(v,p,q,64); print(name,(p,q),''.join(map(str,c)))
