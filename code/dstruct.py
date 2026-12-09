# Structure of D = {d : supp(Ad) subset of supp(d)} on L x R grid (periodic in space, open in time), A = adjacency over F2.
import numpy as np, itertools
def adj(L,R):
    n=L*R; A=np.zeros((n,n),int)
    for r in range(R):
        for j in range(L):
            k=r*L+j
            for q in (r*L+(j+1)%L, r*L+(j-1)%L): A[k,q]^=1
            if r>0: A[k,(r-1)*L+j]^=1
            if r<R-1: A[k,(r+1)*L+j]^=1
    return A%2
def rank2(M):
    M=M.copy()%2; r=0; rows,cols=M.shape
    for c in range(cols):
        p=[i for i in range(r,rows) if M[i,c]]
        if not p: continue
        M[[r,p[0]]]=M[[p[0],r]]
        for i in range(rows):
            if i!=r and M[i,c]: M[i]^=M[r]
        r+=1
    return r
for L,R in [(3,2),(4,2),(4,3),(5,3),(4,4),(6,3),(5,4)]:
    A=adj(L,R); n=L*R; rk=rank2(A)
    sizes=[]
    for m in range(1<<n):
        d=np.array([(m>>k)&1 for k in range(n)]); Ad=A@d%2
        if not np.any(Ad*(1-d)): sizes.append(d.sum())
    sizes=np.array(sizes); nz=sizes[sizes>0]
    print(f'L={L} R={R} n={n} rank(A)={rk} (kernel dim {n-rk}) |D|={len(sizes)} log2|D|/n={np.log2(len(sizes))/n:.2f} min nonzero |d|={nz.min()} mean |d|={nz.mean():.1f}',flush=True)
