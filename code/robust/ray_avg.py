# norm of (1/N) sum_{j<N} tau^j(Z_{c+j}) on an open chain (exact inside the light cone)
import numpy as np, sys
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);Zm=np.diag([1.,-1]).astype(complex)
def kr(ms):
    M=np.array([[1]],complex)
    for m in ms: M=np.kron(M,m)
    return M
h=float(sys.argv[1]); N=int(sys.argv[2]); op=sys.argv[3] if len(sys.argv)>3 else 'Z'
n=2*N+1; c=1
sg=np.array([[1-2*((i>>(n-1-j))&1) for j in range(n)] for i in range(2**n)])
D=np.exp(-1j*np.pi/4*sum(sg[:,j]*sg[:,j+1] for j in range(n-1)))
U=kr([expm(-1j*np.pi/4*X)]*n)@np.diag(D*np.exp(-1j*h*sg.sum(1)))
loc={'Z':Zm,'Y':np.array([[0,-1j],[1j,0]])}[op]
S=np.zeros((2**n,2**n),complex); out=[]
for j in range(N):
    O=kr([np.eye(2)]*(c+j)+[loc]+[np.eye(2)]*(n-c-j-1))
    for t in range(j): O=U.conj().T@O@U
    S+=O; out.append(np.abs(np.linalg.eigvalsh(S/(j+1))).max())
print(f"h={h} ray avg of tau^j({op}_j): "+" ".join(f"{v:.3f}" for v in out))
