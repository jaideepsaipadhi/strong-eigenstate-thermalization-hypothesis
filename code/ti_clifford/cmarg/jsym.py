exec(open('/tmp/ker2.py').read().split("PH=np.array")[0])
m=S.shape[0]
SG=G2(S)
# coordinates: solve x @ S = v ; use pivot columns
R_,piv=None,None
A=G2(S.T)  # D x m
def coords(v):
    # least: solve A x = v
    aug=G2(np.hstack([S.T,v.reshape(-1,1)]))
    red=np.array(aug.row_reduce(),dtype=np.uint8)
    # extract solution from reduced form
    x=np.zeros(m,dtype=np.uint8);r=0
    pivs=[]
    for c in range(m):
        if r<red.shape[0] and red[r,c]==1 and not red[r,:c].any(): pivs.append((r,c));r+=1
    for r,c in pivs: x[c]=red[r,m]
    assert np.array_equal((x@S)%2,v)
    return x
M0=np.array([coords(full(*T0(*unfull(v)))) for v in S]).T  # columns images
M1=np.array([coords(full(*T1(*unfull(v)))) for v in S]).T
# solve J M0 = M1 J  (J m x m) and J invertible
rows=[]
for i in range(m):
    for j in range(m):
        row=np.zeros(m*m,dtype=np.uint8)
        for k in range(m):
            if M0[k,j]: row[i*m+k]^=1      # (J M0)_{ij}=sum_k J_ik M0_kj
            if M1[i,k]: row[k*m+j]^=1      # (M1 J)_{ij}=sum_k M1_ik J_kj
        rows.append(row)
ns=G2(np.array(rows)).null_space()
print("dim of solutions J with J T0 = T1 J:",ns.shape[0])
inv=0
for sol in ns[:200]:
    J=np.array(sol,dtype=np.uint8).reshape(m,m)
    if np.linalg.matrix_rank(G2(J))==m: inv+=1
print("invertible among first 200:",inv)
import random
random.seed(1);best=0;Jinv=None
NS=np.array(ns,dtype=np.uint8)
for _ in range(300):
    c=np.array([random.randint(0,1) for _ in range(NS.shape[0])],dtype=np.uint8)
    J=((c@NS)%2).reshape(m,m)
    r=np.linalg.matrix_rank(G2(J))
    if r>best: best=r
print("max rank of J T0 = T1 J solutions (random combos):",best,"of",m)
# char polys: are T0 and T1 even similar?
cp0=galois.Poly(np.array(G2(M0).characteristic_poly().coeffs) if False else [0]) if False else None
print("rank T0",np.linalg.matrix_rank(G2(M0)),"rank T1",np.linalg.matrix_rank(G2(M1)))
rows2=list(rows)
for i in range(m):
    for j in range(m):
        row=np.zeros(m*m,dtype=np.uint8)
        for k in range(m):
            if M1[k,j]: row[i*m+k]^=1
            if M0[i,k]: row[k*m+j]^=1
        rows2.append(row)
ns2=G2(np.array(rows2)).null_space()
print("dim J with J T0 = T1 J and J T1 = T0 J:",ns2.shape[0])
NS2=np.array(ns2,dtype=np.uint8);best=0
for _ in range(300):
    if NS2.shape[0]==0: break
    c=np.array([random.randint(0,1) for _ in range(NS2.shape[0])],dtype=np.uint8)
    J=((c@NS2)%2).reshape(m,m);best=max(best,np.linalg.matrix_rank(G2(J)))
print("max rank:",best)
# pick an invertible J from ns2; test J^2 and lambda0∘J
lam=np.array([1 if 0 in unfull(v)[0] else 0 for v in S],dtype=np.uint8)  # lambda0 on basis
for _ in range(300):
    c=np.array([random.randint(0,1) for _ in range(NS2.shape[0])],dtype=np.uint8)
    J=((c@NS2)%2).reshape(m,m)
    if np.linalg.matrix_rank(G2(J))==m: break
J2=(J@J)%2
print("J^2 == I:",np.array_equal(J2,np.eye(m,dtype=np.uint8)))
# lambda as row vector acting on coordinates x: lambda(x)=sum x_i lam_i
print("lambda0∘J == lambda0:",np.array_equal((lam@J)%2,lam))
# involutive solutions exist?
cnt=0
for _ in range(2000):
    c=np.array([random.randint(0,1) for _ in range(NS2.shape[0])],dtype=np.uint8)
    Jc=((c@NS2)%2).reshape(m,m)
    if np.array_equal((Jc@Jc)%2,np.eye(m,dtype=np.uint8)): cnt+=1;Ji=Jc
print("involutive swaps found:",cnt)
if cnt: print("lambda0∘Ji == lambda0:",np.array_equal((lam@Ji)%2,lam))
import itertools
res=[]
for c in itertools.product((0,1),repeat=NS2.shape[0]):
    Jc=((np.array(c,dtype=np.uint8)@NS2)%2).reshape(m,m)
    inv_=np.linalg.matrix_rank(G2(Jc))==m
    invol=np.array_equal((Jc@Jc)%2,np.eye(m,dtype=np.uint8))
    lamfix=np.array_equal((lam@Jc)%2,lam)
    res.append((inv_,invol,lamfix))
from collections import Counter
print(Counter(res))
