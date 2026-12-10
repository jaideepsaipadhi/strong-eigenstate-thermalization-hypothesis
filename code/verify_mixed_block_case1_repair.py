"""Checks for the repaired Case I step of notes/mixed_block_product_rigidity.md (Lemma 2).
(1) Counterexample to the original sentence: D_{12} does not commute with (I/2)_1 (x) Phi_2 in general.
(2) Lemma 2 by linear algebra: for a block J=[0,n], all Hermitian R on [1,n] with
    W_J ((I/2)_0 (x) R) W_J^dag of the form (I/2)_0 (x) H  satisfy  D_{[1,n]} R D^dag = (I/2)_1 (x) R''.
"""
import numpy as np, itertools, sys
from scipy.linalg import expm
I2=np.eye(2,dtype=complex);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
P=[I2,X,Y,Z]
def kron(*a):
    out=np.array([[1.+0j]])
    for m in a:out=np.kron(out,m)
    return out
def chain(n,ops):   # ops: dict site->2x2
    return kron(*[ops.get(j,I2) for j in range(n)])
def Dgate(n,i):return expm(-1j*np.pi/4*chain(n,{i:Z,i+1:Z}))
ok=True
# (1) counterexample
rng=np.random.default_rng(1);A=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2));Phi=A@A.conj().T;Phi/=np.trace(Phi)
S=np.kron(I2/2,Phi);D=expm(-1j*np.pi/4*np.kron(Z,Z));d=np.linalg.norm(D@S@D.conj().T-S)
print('(1) ||D (I/2 x Phi) D^dag - I/2 x Phi|| = %.3f  (non-zero: the gate does not commute)'%d);ok&=d>1e-3
# (2) Lemma 2
for h in (1.1,0.37,np.pi/4):
    F=expm(-1j*h*Z);k=expm(-1j*np.pi/4*X);Fk=F@k
    for n in (2,3):            # block [0,n], rest = n sites
        N=n+1;Dall=np.eye(2**N,dtype=complex)
        for i in range(N-1):Dall=Dall@Dgate(N,i)
        W=Dall@kron(*[Fk]*N)@Dall
        Drest=np.eye(2**n,dtype=complex)
        for i in range(n-1):Drest=Drest@Dgate(n,i)
        basis=[kron(*[P[a] for a in idx]) for idx in itertools.product(range(4),repeat=n)]   # Pauli basis on rest
        rows=[]
        for B in basis:
            out=W@np.kron(I2/2,B)@W.conj().T
            T=out.reshape(2,2**n,2,2**n)
            comps=[np.einsum('ab,bjai->ji',p,T) for p in (X,Y,Z)]     # site-0 traceless components
            rows.append(np.concatenate([c.reshape(-1) for c in comps]))
        M=np.array(rows).T;u,s,vh=np.linalg.svd(M);rk=(s>1e-9).sum();null=vh[rk:].conj().T
        worst=0.
        for v in null.T:
            R=sum(c*B for c,B in zip(v,basis));Rp=Drest@R@Drest.conj().T
            T=Rp.reshape(2,2**(n-1),2,2**(n-1))
            worst=max(worst,max(np.linalg.norm(np.einsum('ab,bjai->ji',p,T)) for p in (X,Y,Z)))
        good=(null.shape[1]==4**(n-1)) and worst<1e-8
        print('(2) h=%.3f block of %d sites: solution space dim %d (expected %d), max traceless site-1 component of D R D^dag = %.1e  %s'%(h,N,null.shape[1],4**(n-1),worst,'PASS' if good else 'FAIL'));ok&=good
print('ALL CHECKS PASSED' if ok else 'SOME CHECK FAILED');sys.exit(0 if ok else 1)
