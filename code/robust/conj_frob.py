# Is M^2 conjugate to M(y^2) over F2[y^{+-1}]?  Solve N M^2 = M(y^2) N for N with entries supported in [-W,W].
import numpy as np, itertools, sys
t=sorted(eval(sys.argv[1])); W=int(sys.argv[2])
def pmul(A,B):
    C={}
    for a in A:
        for b in B: C[a+b]=C.get(a+b,0)^1
    return frozenset(e for e,v in C.items() if v)
def padd(A,B): return frozenset(A)^frozenset(B)
T=frozenset(t); one=frozenset({0}); zero=frozenset()
M=[[one,one],[T,padd(T,one)]]
def mmul(X,Y): return [[padd(pmul(X[i][0],Y[0][j]),pmul(X[i][1],Y[1][j])) for j in range(2)] for i in range(2)]
M2=mmul(M,M); T2=frozenset(2*e for e in T); F=[[one,one],[T2,padd(T2,one)]]
# unknowns: 4 entries x (2W+1) coefficients
idx=[(i,j,e) for i in range(2) for j in range(2) for e in range(-W,W+1)]
pos={x:n for n,x in enumerate(idx)}
rows={}
# equation entries: (N M2 - F N)_{ij} = sum_k N_ik M2_kj + F_ik N_kj
eqs={}
for i in range(2):
    for j in range(2):
        for k in range(2):
            for e in range(-W,W+1):
                for m in M2[k][j]: eqs.setdefault((i,j,e+m),set()).symmetric_difference_update({pos[(i,k,e)]})
                for m in F[i][k]: eqs.setdefault((i,j,e+m),set()).symmetric_difference_update({pos[(k,j,e)]})
A=np.zeros((len(eqs),len(idx)),np.uint8)
for r,(key,s) in enumerate(eqs.items()):
    for c in s: A[r,c]=1
# nullspace over F2
def nullspace(A):
    A=A.copy(); m,n=A.shape; piv=[]; r=0
    for c in range(n):
        p=next((i for i in range(r,m) if A[i,c]),None)
        if p is None: continue
        A[[r,p]]=A[[p,r]]
        for i in range(m):
            if i!=r and A[i,c]: A[i]^=A[r]
        piv.append(c); r+=1
        if r==m: break
    free=[c for c in range(n) if c not in piv]; basis=[]
    for f in free:
        v=np.zeros(n,np.uint8); v[f]=1
        for i,c in enumerate(piv):
            if A[i,f]: v[c]=1
        basis.append(v)
    return basis
B=nullspace(A)
print("dimension of solution space:",len(B))
def tomat(v): return [[frozenset(e for (i2,j2,e) in idx if i2==i and j2==j and v[pos[(i,j,e)]]) for j in range(2)] for i in range(2)]
def det(N): return padd(pmul(N[0][0],N[1][1]),pmul(N[0][1],N[1][0]))
# look for invertible N (det a monomial) among small combinations
found=None
for r in range(1,len(B)+1):
    if len(B)>18: break
    for comb in itertools.combinations(range(len(B)),r):
        v=np.zeros(len(idx),np.uint8)
        for c in comb: v^=B[c]
        N=tomat(v); d=det(N)
        if len(d)==1: found=(N,d); break
    if found: break
print("invertible N:", None if not found else ([[sorted(x) for x in row] for row in found[0]], sorted(found[1])))
