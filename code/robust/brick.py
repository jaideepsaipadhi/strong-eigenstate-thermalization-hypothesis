import numpy as np
from scipy.stats import unitary_group
from scipy.optimize import minimize
from scipy.linalg import expm
L=8;n=2**L
def layer(G,start):
    # apply G on bonds (j,j+1), j=start,start+2,... via tensor ops; return matrix
    M=np.eye(n,dtype=complex).reshape([2]*L+[n])
    for j in range(start,L,2):
        a,b=j,(j+1)%L
        M=np.moveaxis(M,[a,b],[0,1]); sh=M.shape
        M=(G@M.reshape(4,-1)).reshape(sh); M=np.moveaxis(M,[0,1],[a,b])
    return M.reshape(n,n)
def blk(A,off):
    psi=A
    for _ in range(L//2-1): psi=np.kron(psi,A)
    psi=psi.reshape([2]*L)
    if off: psi=np.moveaxis(psi,list(range(L)),[(i+1)%L for i in range(L)])
    return psi.reshape(-1)/np.linalg.norm(psi)
CZ=np.diag([1,1,1,-1]).astype(complex)
X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1])
ISW=expm(1j*np.pi/4*(np.kron(X,X)+np.kron(Y,Y)))
rng=np.random.default_rng(4)
def ru(s): return unitary_group.rvs(2,random_state=s)
gates={}
for t in range(2):
    s=10*t; gates[f"CZclass{t}"]=np.kron(ru(s),ru(s+1))@CZ@np.kron(ru(s+2),ru(s+3))
gates["iSWAPclass"]=np.kron(ru(50),ru(51))@ISW@np.kron(ru(52),ru(53))
gates["generic"]=unitary_group.rvs(4,random_state=99)
for nm,G in gates.items():
    U=layer(G,1)@layer(G,0)
    for p in (1,2,3,4):
        Up=np.linalg.matrix_power(U,p)
        f=lambda x: 1-abs(np.vdot(s:=blk(x[:4]+1j*x[4:],0),Up@s))
        r=min((minimize(f,rng.normal(size=8),method='BFGS') for _ in range(12)),key=lambda r:r.fun)
        print(nm,p,f"{r.fun:.1e}",flush=True)
