import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
from blocks import blk
X=np.array([[0,1],[1,0]]);Z=np.diag([1,-1])
V=expm(-1j*0.45*X)@expm(-1j*0.3*Z)@expm(-1j*0.2*X)
rng=np.random.default_rng(0)
for L in (8,10):
    n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1
    cz=np.ones(n)
    for j in range(L): cz*=np.where(bits[:,j]&bits[:,(j+1)%L],-1,1)
    K=V
    for _ in range(L-1):K=np.kron(K,V)
    U=K*cz[None,:];u2=U@U
    f=lambda x: 1-abs(np.vdot(s:=blk(x[:4]+1j*x[4:],L,2),u2@s))
    r=min((minimize(f,rng.normal(size=8),method='BFGS') for _ in range(15)),key=lambda r:r.fun)
    psi=blk(r.x[:4]+1j*r.x[4:],L,2); c=np.vdot(psi,u2@psi)
    w=np.linalg.eigvals(U)
    for lam in (np.sqrt(c),-np.sqrt(c)):
        m=(np.abs(w-lam)<1e-7).sum(); print(L,"scar eigenvalue",np.round(lam,4),"multiplicity",m,flush=True)
    vals,cnt=np.unique(np.round(w,6),return_counts=True)
    big=vals[cnt>2]; print("  big clusters at",np.round(big,3),cnt[cnt>2])
