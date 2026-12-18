import numpy as np
from scipy.optimize import minimize
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex)
L=8;n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1;sg=1-2*bits
b=0.7;rng=np.random.default_rng(1)
def Ust(he,ho):
    zz=sum(sg[:,j]*sg[:,(j+1)%L] for j in range(L))
    hz=sum((he if j%2==0 else ho)*sg[:,j] for j in range(L))
    k=expm(-1j*b*X);K=k
    for _ in range(L-1):K=np.kron(K,k)
    return K*np.exp(-1j*np.pi/4*zz-1j*hz)[None,:]
def blk(A):
    p=A
    for _ in range(L//2-1):p=np.kron(p,A)
    return p/np.linalg.norm(p)
for he,ho in ((0.6,0.6),(0.6,0.3),(0.6,0.9)):
    u=Ust(he,ho);w=np.linalg.eigvals(u)
    th=np.sort(np.angle(w));gaps=np.diff(th);maxdeg=1;c=1
    for g in gaps:
        c=c+1 if g<1e-8 else 1;maxdeg=max(maxdeg,c)
    out=[]
    for p in (2,4,8):
        up=np.linalg.matrix_power(u,p)
        f=lambda x:1-abs(np.vdot(s:=blk(x[:4]+1j*x[4:]),up@s))
        r=min((minimize(f,rng.normal(size=8),method='BFGS') for _ in range(15)),key=lambda r:r.fun)
        out.append(f"U^{p}:{r.fun:.0e}")
    print("h_even",he,"h_odd",ho,"max degeneracy",maxdeg,out,flush=True)
