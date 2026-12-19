import galois,numpy as np,itertools,sys
GF2=galois.GF(2); k=9; F=galois.GF(2**k); M=2**k-1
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
for n in range(60,140,2):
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
    if N.shape[0]>20: print("n",n,"nullity",N.shape[0],"skip",flush=True); continue
    hit=False
    for coef in itertools.product((0,1),repeat=N.shape[0]):
        x=(x0+(np.array(coef)@N if N.shape[0] else 0))%2
        if int(sizes@x)==n: hit=True;break
    if hit: found.append(n); print("n",n,"FOUND",flush=True)
print("k=9 degrees found:",found)
