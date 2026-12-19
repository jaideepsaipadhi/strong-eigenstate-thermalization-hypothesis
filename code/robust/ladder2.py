import numpy as np,sys
from scipy.stats import unitary_group
from scipy.optimize import minimize
C=int(sys.argv[1]);N=2*C;n=2**N;idx=np.arange(n);bits=(idx[:,None]>>np.arange(N))&1
site=lambda r,c: r*C+(c%C)
E=[(site(r,c),site(r,c+1)) for r in (0,1) for c in range(C)]+[(site(0,c),site(1,c)) for c in range(C)]
cz=np.ones(n)
for a,b in E: cz*=np.where(bits[:,a]&bits[:,b],-1,1)
def st(blk,groups):
    amp=np.ones(n,complex)
    for g in groups: amp*=blk[sum(bits[:,s]<<i for i,s in enumerate(g))]
    return amp/np.linalg.norm(amp)
V=unitary_group.rvs(2,random_state=4)
def Uapply(v):
    v=v*cz; T=v.reshape([2]*N)
    for q in range(N): T=np.moveaxis(np.tensordot(V,T,axes=([1],[N-1-q])),0,N-1-q)
    return T.reshape(-1)
rung=[(site(0,c),site(1,c)) for c in range(C)]
rng=np.random.default_rng(2)
f=lambda x: 1-abs(np.vdot(s:=st(x[:4]+1j*x[4:],rung),Uapply(s)))
r=min((minimize(f,rng.normal(size=8),method='BFGS') for _ in range(10)),key=lambda r:r.fun)
A=r.x[:4]+1j*r.x[4:];A/=np.linalg.norm(A)
print(C,f"{r.fun:.1e}","block",np.round(A,3),"schmidt",np.round(np.linalg.svd(A.reshape(2,2),compute_uv=False),4))
