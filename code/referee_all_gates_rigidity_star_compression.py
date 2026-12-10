# Referee check of the collaborator's identity (star):  D^dag ( Z_0 (M^dag A M) e_{n+1} ) D = -lambda Y_1 T(A) Z_{n+2},  A on sites [1,n].
# N(A) := LHS is an isometry; a solution exists iff the compression C_{PQ} = <Y_1 T(P) Z_{n+2}, N(Q)> has a unimodular eigenvalue.
import numpy as np,itertools,sys
from scipy.linalg import expm
P=[np.eye(2,dtype=complex),np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1]).astype(complex)]
X,Y,Z=P[1],P[2],P[3]
def run(n,b,h):
    L=n+4;Dm=2**L;idx=np.arange(Dm);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
    d=np.exp(-1j*np.pi/4*(zs*np.roll(zs,-1,1)).sum(1))
    M=expm(-1j*b*X)@expm(-1j*h*Z);e=np.cos(2*h)*Y+np.sin(2*h)*X
    def kron(ops):
        O=np.array([[1.]],complex)
        for o in ops:O=np.kron(O,o)
        return O
    strs=list(itertools.product(range(4),repeat=n))
    Mn=kron([M]*n)
    C=np.zeros((4**n,4**n),complex)
    Ns=[];Ts=[]
    for q in strs:
        A=kron([P[a] for a in q]);Ap=Mn.conj().T@A@Mn
        O=np.kron(np.kron(np.kron(Z,Ap),e),np.eye(4))                 # sites 0 | 1..n | n+1 | n+2,n+3
        Ns.append((np.conj(d)[:,None]*O*d[None,:]).reshape(-1))      # D^dag O D
        Ts.append(kron([P[0],Y]+[P[a] for a in q]+[Z,P[0]]).reshape(-1))   # Y_1 T(A) Z_{n+2}: sites 0 | 1 | 2..n+1 | n+2 | n+3
    Ns=np.array(Ns);Ts=np.array(Ts);C=-(Ts.conj()@Ns.T)/Dm
    ev=np.linalg.eigvals(C);return abs(ev).max()
for b,h in ((0.6,1.1),(1.0,0.37),(0.3,0.9),(np.pi/4,1.1),(0.6,0.0),(0.6,np.pi/2)):
    print('b=%.3f h=%.3f: spectral radius of the compression for n=1,2,3,4 (W=3..6): '%(b,h)+', '.join('%.4f'%run(n,b,h) for n in (1,2,3,4)))
