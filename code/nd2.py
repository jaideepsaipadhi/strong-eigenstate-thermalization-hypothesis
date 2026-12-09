import sys
K=5  # keep c^0..c^4
def padd(a,b): return [a[i]+b[i] for i in range(K)]
def pmulp(a,b):
    r=[0]*K
    for i in range(K):
        if a[i]:
            for j in range(K-i): r[i+j]+=a[i]*b[j]
    return r
def nz(a): return any(abs(x)>1e-12 for x in a)
def pm1(p,q):
    if p=='I': return 1,q
    if q=='I': return 1,p
    if p==q: return 1,'I'
    t={('X','Y'):(1j,'Z'),('Y','Z'):(1j,'X'),('Z','X'):(1j,'Y')}
    if (p,q) in t: return t[(p,q)]
    ph,r=t[(q,p)]; return -ph,r
def mul(A,B):
    R={}
    for ka,a in A.items():
        da=dict(ka)
        for kb,b in B.items():
            o=pmulp(a,b)
            if not nz(o): continue
            d=dict(da); ph=1
            for k,v in kb:
                f,r=pm1(d.get(k,'I'),v); ph*=f
                if r=='I': d.pop(k,None)
                else: d[k]=r
            key=tuple(sorted(d.items())); R[key]=padd(R.get(key,[0]*K),[ph*x for x in o])
    return {k:v for k,v in R.items() if nz(v)}
S=[1,0,-.5,0,-.125]; C=[0,1,0,0,0]; neg=lambda a:[-x for x in a]
def single(j,p):
    n=lambda q:tuple(sorted([(j,q),(j-1,'Z'),(j+1,'Z')]))
    if p=='Z': return {n('Y'):neg(C),n('X'):neg(S)}
    if p=='X': return {n('X'):neg(C),n('Y'):S}
    return {((j,'Z'),):[-1,0,0,0,0]}
def step(A):
    R={}
    for key,a in A.items():
        T={():a}
        for jp in key: T=mul(T,single(*jp))
        for k,v in T.items(): R[k]=padd(R.get(k,[0]*K),v)
    # truncate: drop strings whose amplitude starts at order >2 (weight >= c^6)
    return {k:v for k,v in R.items() if nz(v[:3])}
A={((0,'Z'),):[1,0,0,0,0]}
for d in range(1,int(sys.argv[1])+1):
    A=step(A)
    F=[0]*K
    for k,v in A.items():
        sg=1 if dict(k).get(0,'I') in 'IZ' else -1
        w=pmulp(v,[x.conjugate() if isinstance(x,complex) else x for x in v])
        F=padd(F,[sg*x for x in w])
    F=[complex(x).real for x in F]; sgn=1 if F[0]>0 else -1; F=[sgn*x for x in F]
    a2=F[2]; a4=F[4]; N=-a2/2; R=a4-a2*a2/2   # log(1+a2c^2+a4c^4)=a2c^2+(a4-a2^2/2)c^4
    print(d,len(A),'F=1%+.3fc^2%+.3fc^4'%(a2,a4),' N=%.1f R=%.2f R/N=%.2f R/N^2=%.3f'%(N,R,R/N if N else 0,R/N**2 if N else 0),flush=True)
