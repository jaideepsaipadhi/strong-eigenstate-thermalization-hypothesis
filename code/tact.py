# How does translation T act on the beta-chain? HS fraction of T^j(C_0) inside C_N (window K=2+2N)
import numpy as np, sys
exec(open('dist.py').read().split("for P,name in")[0])
Cs=[iter_(C0,beta,n) for n in range(N)]
B=[np.eye(2**K)]
for Cn in Cs: B=[b@c for b in B for c in Cn]
Q,_=np.linalg.qr(np.array([b.ravel() for b in B]).T)
def T(A):
    d=2**K; A=A.reshape([2]*(2*K)); perm=[K-1]+list(range(K-1))
    return A.transpose(perm+[p+K for p in perm]).reshape(d,d)
tr0=[c for c in C0 if abs(np.trace(c))<1e-8]
for j in range(1,5):
    fr=[]
    for c in tr0:
        y=c
        for _ in range(j): y=T(y)
        pr=Q@(Q.conj().T@y.ravel()); fr.append(np.linalg.norm(pr)/np.linalg.norm(y))
    print(f'h={sys.argv[1]} T^{j}(C_0): HS fraction in C_N =',' '.join(f'{f:.3f}' for f in fr))
