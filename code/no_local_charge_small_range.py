# Smallest singular value of (tau - lambda) on translation-invariant densities of range <= 3, for U = M^{(x)L} D, J = pi/4.
# Ring L = 8, so images (range <= 5) do not wrap.  lambda = +1 (charges of U) and -1 (charges of U^2 odd under U).
import numpy as np,itertools
from scipy.stats import unitary_group
from scipy.linalg import expm
P=[np.eye(2,dtype=complex),np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1]).astype(complex)]
L=8;D=2**L;idx=np.arange(D);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
d=np.exp(-1j*np.pi/4*(zs*np.roll(zs,-1,1)).sum(1))
perm=np.array([int(''.join(map(str,np.roll(b,1))),2) for b in bits])       # translation by one site
def kron(ops):
    O=np.array([[1.]],complex)
    for o in ops:O=np.kron(O,o)
    return O
shapes=[s for k in (1,2,3) for s in itertools.product(range(4),repeat=k) if s[0]!=0 and s[-1]!=0]
def tsum(O):
    S=np.zeros_like(O);X=O
    for _ in range(L):S+=X;X=X[np.ix_(perm,perm)]
    return S
Qs=[tsum(kron([P[a] for a in s]+[P[0]]*(L-len(s)))) for s in shapes]
def test(M,name):
    K=kron([M]*L);U=K*d[None,:];Ud=U.conj().T
    out=[]
    for lam in (1,-1):
        V=np.array([(Ud@Q@U-lam*Q).reshape(-1) for Q in Qs]).T
        out.append(np.linalg.svd(V,compute_uv=False)[-1]/np.sqrt(D*L))
    print('%-34s smallest singular value of (tau-1): %.4f   of (tau+1): %.4f   [%d densities]'%(name,out[0],out[1],len(shapes)))
rng=np.random.default_rng(4);X,Z=P[1],P[3]
for t in range(3):
    M=unitary_group.rvs(2,random_state=rng);test(M/np.sqrt(np.linalg.det(M)),'Haar-random gate %d'%t)
test(expm(-1j*0.6*X)@expm(-1j*1.1*Z),'kick 0.6, field 1.1')
test(expm(-1j*np.pi/4*X)@expm(-1j*1.1*Z),'self-dual, field 1.1')
test(expm(-1j*1.1*Z),'Z-rotation only (control)')
test(expm(-1j*np.pi/4*X),'self-dual, field 0 (Clifford control)')
