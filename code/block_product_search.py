import numpy as np,sys,time
from scipy.linalg import expm
from scipy.optimize import minimize
X=np.array([[0,1],[1,0]],complex)
L,b,p,h,nr=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]);D=2**L;idx=np.arange(D);bits=(idx[:,None]>>np.arange(L))&1;zs=1-2*bits
diag=np.exp(-1j*(np.pi/4*(zs*np.roll(zs,-1,1)).sum(1)+h*zs.sum(1)));ux=expm(-1j*np.pi/4*X)
def U(v):
    M=(diag*v).reshape([2]*L)
    for j in range(L):M=np.moveaxis(np.tensordot(ux,np.moveaxis(M,L-1-j,0),axes=(1,0)),0,L-1-j)
    return M.reshape(-1)
n=2**b
def build(a):
    q=np.array([1.+0j])
    for m in range(L//b):q=np.kron(a,q)
    return q
def f(x):
    a=x[:n]+1j*x[n:];a=a/np.linalg.norm(a);q=build(a);w=q
    for _ in range(p):w=U(w)
    return -abs(np.vdot(q,w))
rng=np.random.default_rng(int(1000*h)+b*7+p);vals=[];t0=time.time()
for it in range(nr):
    r=minimize(f,rng.normal(size=2*n),method='BFGS',options={'gtol':1e-9,'maxiter':300});vals.append(-r.fun)
vals=np.sort(vals)[::-1]
print('L=%d block=%d period=%d h=%.2f runs=%d: #reaching 1: %d ; top values:'%(L,b,p,h,nr,(vals>1-1e-6).sum()),np.round(vals[:6],4),' (%.0fs)'%(time.time()-t0),flush=True)
