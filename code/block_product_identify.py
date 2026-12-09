import numpy as np,sys
from scipy.linalg import expm
from scipy.optimize import minimize
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex)
L,b,p,h,nr=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]);D=2**L;idx=np.arange(D);bits=(idx[:,None]>>np.arange(L))&1;zs=1-2*bits
diag=np.exp(-1j*(np.pi/4*(zs*np.roll(zs,-1,1)).sum(1)+h*zs.sum(1)));ux=expm(-1j*np.pi/4*X)
def U(v):
    M=(diag*v).reshape([2]*L)
    for j in range(L):M=np.moveaxis(np.tensordot(ux,np.moveaxis(M,L-1-j,0),axes=(1,0)),0,L-1-j)
    return M.reshape(-1)
def T(v): return v.reshape([2]*L).transpose([L-1]+list(range(L-1))).reshape(-1)
n=2**b
def build(a,bb=b):
    q=np.array([1.+0j])
    for m in range(L//bb):q=np.kron(a,q)
    return q
# scar
minus=np.array([1,-1])/np.sqrt(2);Fd=expm(1j*h*Z);Dd=expm(1j*np.pi/4*np.kron(Z,Z))
best=None
for d in (Dd@np.kron(minus,Fd@minus),Dd@np.kron(Fd@minus,minus)):
    s=build(d,2);r=np.linalg.norm(U(U(s))-np.cos(2*h)*s)
    if best is None or r<best[0]:best=(r,s)
print('scar residual',best[0]);s=best[1]
B=np.array([s,T(s),U(s),T(U(s))]).T;Q,_=np.linalg.qr(B)
def f(x):
    a=x[:n]+1j*x[n:];a=a/np.linalg.norm(a);q=build(a);w=q
    for _ in range(p):w=U(w)
    return -abs(np.vdot(q,w))
rng=np.random.default_rng(int(1000*h)+b*7+p)
for it in range(nr):
    r=minimize(f,rng.normal(size=2*n),method='BFGS',options={'gtol':1e-9,'maxiter':300})
    a=r.x[:n]+1j*r.x[n:];q=build(a/np.linalg.norm(a))
    print('  val %.5f  weight in scar multiplet %.6f'%(-r.fun,np.linalg.norm(Q.conj().T@q)**2))
