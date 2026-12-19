# Check Lemma no_glider: traceless local H on [0,w-1] with tau_M(H)=T(H), tau_M(O)=D^dag M^dag O M D.
import numpy as np, itertools
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex);I=np.eye(2)
P=[I,X,Y,Z]
def kron(ops):
    M=np.array([[1]],complex)
    for o in ops: M=np.kron(M,o)
    return M
def check(b,h,w):
    N=w+2  # sites -1..w  -> window index 0..N-1 (site j -> j+1)
    M=expm(-1j*b*X)@expm(-1j*h*Z)
    Mall=kron([M]*N)
    zz=np.zeros(2**N)
    for i in range(2**N):
        bits=[(i>>(N-1-k))&1 for k in range(N)]; s=[1-2*x for x in bits]
        zz[i]=sum(s[k]*s[k+1] for k in range(N-1))
    Dg=np.diag(np.exp(-1j*np.pi/4*zz))
    tau=lambda O: Dg.conj().T@(Mall.conj().T@O@Mall)@Dg
    cols=[]
    for lab in itertools.product(range(4),repeat=w):
        if all(a==0 for a in lab): continue
        H=kron([I]+[P[a] for a in lab]+[I])           # sites 0..w-1
        TH=kron([I,I]+[P[a] for a in lab])            # shifted to 1..w
        cols.append((tau(H)-TH).ravel())
    A=np.array(cols).T
    s=np.linalg.svd(A,compute_uv=False)
    return s[-1]/s[0], (s<1e-9*s[0]).sum()
for b,h in [(0.3,0.7),(0.5,0.2),(np.pi/8,1.0)]:
    for w in (1,2,3,4):
        print("b,h",b,h,"w",w,"min rel sv / nullity",check(b,h,w))
