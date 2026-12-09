import numpy as np,sys
from scipy.linalg import expm
from scipy.optimize import minimize
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex)
L=8;h=float(sys.argv[1]);D=2**L;idx=np.arange(D);bits=(idx[:,None]>>np.arange(L))&1;zs=1-2*bits
diag=np.exp(-1j*(np.pi/4*(zs*np.roll(zs,-1,1)).sum(1)+h*zs.sum(1)));ux=expm(-1j*np.pi/4*X)
def U(v):
    M=(diag*v).reshape([2]*L)
    for j in range(L):M=np.moveaxis(np.tensordot(ux,np.moveaxis(M,L-1-j,0),axes=(1,0)),0,L-1-j)
    return M.reshape(-1)
def build(a):
    p=np.array([1.+0j])
    for m in range(L//2):p=np.kron(a,p)
    return p
def f(x):
    a=x[:4]+1j*x[4:];a=a/np.linalg.norm(a);p=build(a);return -abs(np.vdot(p,U(U(p))))
minus=np.array([1,-1])/np.sqrt(2);Dd=expm(1j*np.pi/4*np.kron(Z,Z));Fd=expm(1j*h*Z)
A=Dd@np.kron(Fd@minus,minus);Bm=Dd@np.kron(minus,Fd@minus)
rng=np.random.default_rng(1);found=[]
for it in range(40):
    r=minimize(f,rng.normal(size=8),method='BFGS',options={'gtol':1e-10,'maxiter':400})
    a=r.x[:4]+1j*r.x[4:];a/=np.linalg.norm(a);found.append((-r.fun,abs(np.vdot(A,a)),abs(np.vdot(Bm,a))))
found.sort(reverse=True)
good=[x for x in found if x[0]>1-1e-6]
print('h',h,'runs',len(found),'converged to |<U^2>|=1:',len(good),' of these: overlap with A ~1:',sum(x[1]>1-1e-4 for x in good),' with mirror B ~1:',sum(x[2]>1-1e-4 for x in good),' neither:',sum(max(x[1],x[2])<1-1e-4 for x in good))
print(' best non-unit local maxima:',[round(x[0],4) for x in found if x[0]<=1-1e-6][:5])
