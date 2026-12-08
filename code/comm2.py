# Do the beta-chain block C_n (n<N) and the mirror chain C'_m = beta^{-m}(C'_0) (m<N) commute in the window [0,K), K=2+2N?
import numpy as np, sys
exec(open('loc.py').read().split("M=4\nUm=U(M)")[0])
def ombig(A,a,K):  # embed op A on sites a..a+k-1 into K sites
    k=int(np.log2(A.shape[0])+.5); return np.kron(np.kron(np.eye(2**a),A),np.eye(2**(K-a-k)))
def binv(A,M,Um):  # beta^{-1} = T^{-1} tau : tau then shift left
    B=Um@A@Um.conj().T; d=2**M; B=B.reshape([2]*(2*M)); perm=list(range(1,M))+[0]
    return B.transpose(perm+[p+M for p in perm]).reshape(d,d)
def nullspace_ops(gens,K,sites):  # ops on 'sites'(2 consecutive starting a) commuting with gens
    a=sites; basis=[ombig(np.kron(P,Q),a,K) for P in (I,X,Y,Z) for Q in (I,X,Y,Z)]
    A=np.array([np.concatenate([(B@g-g@B).ravel() for g in gens]) for B in basis]).T
    u,s,vh=np.linalg.svd(A,full_matrices=False); return [sum(c*b for c,b in zip(v.conj(),basis)) for v,sv in zip(vh,s) if sv<1e-8]
N=int(sys.argv[2]); K=2+2*N; UK=U(K)
# C_0 on sites 0,1: commute with beta(single-site ops at 0,1); beta of op on [0,K-2) fits in K sites
g=[ ombig(P,s,K) for s in (0,1) for P in (X,Z)]
gb=[beta(x,K,UK) for x in g]
C0=nullspace_ops(gb,K,0)
# C'_0 on sites K-2,K-1: commute with beta^{-1}(single-site ops at K-2,K-1)
gp=[ ombig(P,s,K) for s in (K-2,K-1) for P in (X,Z)]
gpb=[binv(x,K,UK) for x in gp]
Cp0=nullspace_ops(gpb,K,K-2)
print('dims',len(C0),len(Cp0))
def iter_(ops,f,n):
    for _ in range(n): ops=[f(o,K,UK) for o in ops]
    return ops
for n in range(N):
    Cn=iter_(C0,beta,n)
    for m in range(N):
        Cm=iter_(Cp0,binv,m)
        mx=max(np.linalg.norm(a@b-b@a) for a in Cn for b in Cm)
        print(f'n={n} m={m} (n+m<N: {n+m<N}) max||[C_n,C_m]|| = {mx:.2e}')
