# Collaborator's generalised family (star_{n,w}):  D^dag( Z_0 (M^dag A M) e_{n+1} ) D = mu w_1 T(A) Z_{n+2},  w any unit equatorial Pauli.
# A unitary solution needs a unimodular eigenvalue of the compression; scan w.
import numpy as np,itertools
from scipy.linalg import expm
P=[np.eye(2,dtype=complex),np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1]).astype(complex)]
X,Y,Z=P[1],P[2],P[3]
def kron(ops):
    O=np.array([[1.]],complex)
    for o in ops:O=np.kron(O,o)
    return O
def radius(n,b,h,phi):
    L=n+4;Dm=2**L;idx=np.arange(Dm);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
    d=np.exp(-1j*np.pi/4*(zs*np.roll(zs,-1,1)).sum(1));M=expm(-1j*b*X)@expm(-1j*h*Z);e=np.cos(2*h)*Y+np.sin(2*h)*X;w=np.cos(phi)*X+np.sin(phi)*Y
    strs=list(itertools.product(range(4),repeat=n));Mn=kron([M]*n);Ns=[];Ts=[]
    for q in strs:
        A=kron([P[a] for a in q]);Ap=Mn.conj().T@A@Mn
        O=np.kron(np.kron(np.kron(Z,Ap),e),np.eye(4));Ns.append((np.conj(d)[:,None]*O*d[None,:]).reshape(-1))
        Ts.append(kron([P[0],w]+[P[a] for a in q]+[Z,P[0]]).reshape(-1))
    C=(np.array(Ts).conj()@np.array(Ns).T)/Dm;return abs(np.linalg.eigvals(C)).max()
phis=np.linspace(0,np.pi,13)
for b,h in ((0.6,1.1),(1.0,0.37),(0.6,0.0)):
    for n in (1,2,3):
        r=[radius(n,b,h,p) for p in phis];print('b=%.1f h=%.2f n=%d: max over 13 cap directions w of the spectral radius = %.4f (min %.4f)'%(b,h,n,max(r),min(r)))
