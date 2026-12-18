import galois,numpy as np,itertools
GF2=galois.GF(2); k=8; F=galois.GF(2**k); M=2**k-1
seen=set(); cos=[]
for d in range(1,M):
    if d in seen: continue
    c=sorted({(d*2**l)%M for l in range(k)}); seen|=set(c); cos.append(c)
cos.append([0]); a=F.primitive_element
els=[[a**e for e in c] for c in cos]; sizes=np.array([len(c) for c in cos])
def colbits(j): return np.array([[ (int(sum((x**j for x in cs),F(0)))>>b)&1 for b in range(k)] for cs in els]).T
n=46
rows=[];rhs=[]
for j in range(1,n-3,2): rows+=list(colbits(j)); rhs+=[0]*k
rows+=list(colbits(n-3)); rhs+=[1]+[0]*(k-1); rows+=list(colbits(M-1)); rhs+=[0]*k
A=GF2(np.array(rows)%2); b=GF2(np.array(rhs)); R=np.array(np.hstack([A,b.reshape(-1,1)]).row_reduce()); nc=A.shape[1]
x0=np.zeros(nc,dtype=int)
for i in range(R.shape[0]):
    nz=np.nonzero(R[i,:nc])[0]
    if len(nz): x0[nz[0]]=R[i,nc]
N=np.array(A.null_space())
for coef in itertools.product((0,1),repeat=N.shape[0]):
    x=(x0+(np.array(coef)@N if N.shape[0] else 0))%2
    if int(sizes@x)==n: break
T=[t for i in range(nc) if x[i] for t in els[i]]
P=galois.Poly([1],field=F)
for t in T: P*=galois.Poly([1,t],field=F)
c=[int(v) for v in P.coefficients(order='asc')]
assert [i for i in range(1,len(c),2) if c[i]]==[3]
Aexp=[i-2 for i in range(2,len(c),2) if c[i]]
print("deg P",P.degree,"Aexp",Aexp)
open('k8A.txt','w').write(repr(Aexp))
