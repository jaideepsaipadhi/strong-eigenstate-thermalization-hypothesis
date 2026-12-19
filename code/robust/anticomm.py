import numpy as np, sys
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);Zm=np.diag([1.,-1]).astype(complex)
def kr(ms):
    M=np.array([[1]],complex)
    for m in ms: M=np.kron(M,m)
    return M
dmax=int(sys.argv[2]); n=2*dmax+3; c=n//2
for h in [float(a) for a in sys.argv[1].split(',')]:
    sg=np.array([[1-2*((i>>(n-1-j))&1) for j in range(n)] for i in range(2**n)])
    D=np.exp(-1j*np.pi/4*sum(sg[:,j]*sg[:,j+1] for j in range(n-1)))
    U=kr([expm(-1j*np.pi/4*X)]*n)@np.diag(D*np.exp(-1j*h*sg.sum(1)))
    Z0=np.diag(sg[:,c]).astype(complex); O=Z0.copy(); out=[]
    for d in range(1,dmax+1):
        O=U.conj().T@O@U; A=Z0@O+O@Z0; out.append(np.abs(np.linalg.eigvalsh(A)).max())
    print(f"h={h:.4f}: ||{{Z0,tau^d Z0}}||, d=1..{dmax}: "+" ".join(f"{v:.3f}" for v in out),flush=True)
