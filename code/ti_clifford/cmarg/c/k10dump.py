import galois,numpy as np,itertools,sys
GF2=galois.GF(2); k=10; F=galois.GF(2**k); M=2**k-1
seen=set(); cos=[]
for d in range(1,M):
    if d in seen: continue
    c=sorted({(d*2**l)%M for l in range(k)}); seen|=set(c); cos.append(c)
cos.append([0]); a=F.primitive_element
E=[F([int(a**e) for e in c]) for c in cos]; sizes=np.array([len(c) for c in cos])
cache={}
def colbits(j):
    j%=M
    if j in cache: return cache[j]
    v=np.array([[ (int(np.sum(cs**j))>>b)&1 for b in range(k)] for cs in E]).T
    cache[j]=v; return v
found=[]
for n in range(150,240,2):
    rows=[];rhs=[]
    for j in range(1,n-3,2): rows.append(colbits(j)); rhs+=[0]*k
    rows.append(colbits(n-3)); rhs+=[1]+[0]*(k-1); rows.append(colbits(M-1)); rhs+=[0]*k
    A=GF2(np.vstack(rows)%2); b=GF2(np.array(rhs))
    R=np.array(np.hstack([A,b.reshape(-1,1)]).row_reduce()); nc=A.shape[1]
    if any(R[i,:nc].sum()==0 and R[i,nc]==1 for i in range(R.shape[0])): continue
    x0=np.zeros(nc,dtype=int)
    for i in range(R.shape[0]):
        nz=np.nonzero(R[i,:nc])[0]
        if len(nz): x0[nz[0]]=R[i,nc]
    N=np.array(A.null_space())
    with open(f"sys10_{n}.txt","w") as f:
        f.write(f"{A.shape[0]} {nc} {n}\n"+" ".join(map(str,sizes))+"\n")
        for r_,bb in zip(np.array(A),np.array(b)): f.write("".join(map(str,r_))+" "+str(int(bb))+"\n")
    continue
    nn=N.shape[0]; hit=False
    rng=np.random.default_rng(1); Ni=N.astype(np.int64)
    for _ in range(16):
        C=rng.integers(0,2,size=(1<<16,nn))
        X=(x0[None,:]+C@Ni)%2
        wts=X@sizes
        idx=np.nonzero(wts==n)[0]
        if len(idx): x=X[idx[0]]; hit=True; break
    print("n",n,"nullity",nn,"hit",hit,flush=True)
    if hit:
        T=[t for i in range(nc) if x[i] for t in E[i]]
        P=galois.Poly([1],field=F)
        for t in T: P*=galois.Poly([1,int(t)],field=F)
        c=[int(v) for v in P.coefficients(order='asc')]
        assert [i for i in range(1,len(c),2) if c[i]]==[3]
        Aexp=[i-2 for i in range(2,len(c),2) if c[i]]
        print("deg",P.degree,"Aexp",Aexp,flush=True); open("k10A.txt","w").write(repr(Aexp)); raise SystemExit
print("k=9 degrees found:",found)
