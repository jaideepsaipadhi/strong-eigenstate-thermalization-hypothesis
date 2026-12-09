import sys
# Pauli as (x,z) bits; product phase via standard formula. amplitudes truncated: (a0,a1) = a0 + a1*c, drop c^2
def pmul(p,q):  # single-site paulis 'I','X','Y','Z' -> (phase,res)
    if p=='I': return 1,q
    if q=='I': return 1,p
    if p==q: return 1,'I'
    t={('X','Y'):(1j,'Z'),('Y','Z'):(1j,'X'),('Z','X'):(1j,'Y')}
    if (p,q) in t: return t[(p,q)]
    ph,r=t[(q,p)]; return -ph,r
def mul(A,B):
    R={}
    for ka,(a0,a1) in A.items():
        da=dict(ka)
        for kb,(b0,b1) in B.items():
            o0=a0*b0; o1=a0*b1+a1*b0
            if o0==0 and o1==0: continue
            d=dict(da); ph=1
            for k,v in kb:
                f,r=pmul(d.get(k,'I'),v); ph*=f
                if r=='I': d.pop(k,None)
                else: d[k]=r
            key=tuple(sorted(d.items())); x=R.get(key,(0,0)); R[key]=(x[0]+ph*o0,x[1]+ph*o1)
    return {k:v for k,v in R.items() if abs(v[0])>1e-12 or abs(v[1])>1e-12}
def single(j,p):
    n=lambda q:tuple(sorted([(j,q),(j-1,'Z'),(j+1,'Z')]))
    if p=='Z': return {n('Y'):(0,-1),n('X'):(-1,0)}
    if p=='X': return {n('X'):(0,-1),n('Y'):(1,0)}
    return {((j,'Z'),):(-1,0)}
def step(A):
    R={}
    for key,(a0,a1) in A.items():
        T={():(a0,a1)}
        for (j,p) in key: T=mul(T,single(j,p))
        for k,v in T.items(): x=R.get(k,(0,0)); R[k]=(x[0]+v[0],x[1]+v[1])
    return {k:v for k,v in R.items() if abs(v[0])>1e-12 or abs(v[1])>1e-12}
A={((0,'Z'),):(1,0)}; D=int(sys.argv[1])
for d in range(1,D+1):
    A=step(A)
    main=[k for k,v in A.items() if abs(v[0])>1e-12]; assert len(main)==1; m=main[0]
    sg=lambda k:1 if dict(k).get(0,'I') in 'IZ' else -1
    flip=sum(abs(v[1])**2 for k,v in A.items() if k!=m and sg(k)!=sg(m))
    allw=sum(abs(v[1])**2 for k,v in A.items() if k!=m)
    print(d,len(m),len(A),round(flip,3),round(allw,3),flush=True)
