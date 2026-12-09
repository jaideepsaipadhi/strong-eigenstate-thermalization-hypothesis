import numpy as np, sys, itertools
from scipy.sparse.linalg import LinearOperator, eigs
t=int(sys.argv[1]); n=2**t
X=np.array([[0,1],[1,0]]); kick=(np.eye(2)-1j*X)/np.sqrt(2)
K=np.array([[1]]); 
for _ in range(t): K=np.kron(K,kick)
z=np.array([[1-2*((s>>j)&1) for j in range(t)] for s in range(n)])
zz=np.array([sum(z[s,j]*z[s,(j+1)%t] for j in range(t)) if t>2 else sum(z[s,j]*z[s,j+1] for j in range(t-1))+(z[s,0]*z[s,t-1] if t==2 else 0) for s in range(n)])
V=K@np.diag(np.exp(-1j*np.pi/4*zz))
Q=z.sum(1)
Qb=(Q[:,None,None,None]-Q[None,:,None,None]+Q[None,None,:,None]-Q[None,None,None,:])==0
Vs=[V,V.conj(),V,V.conj()]
def mv(v):
    a=v.reshape(n,n,n,n)
    a=np.einsum('ai,ijkl->ajkl',Vs[0],a); a=np.einsum('bj,ijkl->ibkl',Vs[1],a)
    a=np.einsum('ck,ijkl->ijcl',Vs[2],a); a=np.einsum('dl,ijkl->ijkd',Vs[3],a)
    return (a*Qb).ravel()
N=n**4
if N<=4096:
    M=np.array([mv(e) for e in np.eye(N)]).T; ev=np.linalg.eigvals(M)
else:
    ev=eigs(LinearOperator((N,N),matvec=mv,dtype=complex),k=int(sys.argv[2]),which='LM',tol=1e-6,return_eigenvectors=False)
a=np.sort(np.abs(ev))[::-1]
print('t=%d unimodular(>.999): %d   next |lambda|: %s'%(t,(a>.999).sum(),np.round(a[(a<=.999)][:6],4)))
