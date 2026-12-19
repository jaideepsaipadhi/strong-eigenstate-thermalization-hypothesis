# generic h: which (k,a) have {Z0, T^a tau^k Z0} = 0 exactly? (open chain, exact within light cone)
import numpy as np, sys
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex)
h=float(sys.argv[1]); kmax=int(sys.argv[2])
def run(n,c):
    sg=np.array([[1-2*((i>>(n-1-j))&1) for j in range(n)] for i in range(2**n)])
    D=np.exp(-1j*np.pi/4*sum(sg[:,j]*sg[:,j+1] for j in range(n-1)))
    U=None
    kx=expm(-1j*np.pi/4*X)
    def Uapply(M):  # U^dag M U with U = k^{⊗n} D F
        return M
    Ud=np.diag(D*np.exp(-1j*h*sg.sum(1)))
    K=np.array([[1]],complex)
    for _ in range(n): K=np.kron(K,kx)
    U=K@Ud
    return sg,U
for k in range(1,kmax+1):
    n=2*k+1+2*k+2   # Z0 at center, copies shifted by |a|<=2k
    n=min(n,13)
    c=n//2; sg,U=run(n,c)
    res=[]
    for a in range(-2*k,2*k+1):
        if abs(a)+k>c-1 and abs(a)>0: continue
        O=np.diag(sg[:,c+a]).astype(complex)
        for t in range(k): O=U.conj().T@O@U
        Z0=np.diag(sg[:,c]).astype(complex)
        nr=np.linalg.norm(Z0@O+O@Z0,2)
        if nr<1e-9: res.append(a)
    print(f"k={k}: exactly anticommuting shifts a = {res}",flush=True)
