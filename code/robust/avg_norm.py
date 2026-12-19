# ||A_W||, A_W = (1/W) sum_{t<W} U^{-t} m U^t, m = (1/L) sum_x Z_x  (A_W commutes with T)
import numpy as np, sys
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex)
def kr(o):
    M=np.array([[1]],complex)
    for x in o: M=np.kron(M,x)
    return M
h=float(sys.argv[1]); Wmax=int(sys.argv[2])
for L in [int(a) for a in sys.argv[3:]]:
    n=2**L;idx=np.arange(n);sg=1-2*((idx[:,None]>>(L-1-np.arange(L)))&1)
    D=np.exp(-1j*np.pi/4*sum(sg[:,j]*sg[:,(j+1)%L] for j in range(L)))
    U=kr([expm(-1j*np.pi/4*X)]*L)@np.diag(D*np.exp(-1j*h*sg.sum(1)))
    O=np.diag(sg.sum(1)/L).astype(complex); S=np.zeros_like(O); out=[]
    for W in range(1,Wmax+1):
        S+=O; out.append(np.abs(np.linalg.eigvalsh(S/W)).max()); O=U.conj().T@O@U
    print(f"L={L}: "+" ".join(f"{v:.3f}" for v in out),flush=True)
