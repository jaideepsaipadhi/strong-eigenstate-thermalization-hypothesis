import numpy as np
from scipy.stats import unitary_group
from scipy.optimize import minimize
from blocks import blk
L=8;n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1
cz=np.ones(n)
for j in range(L): cz*=np.where(bits[:,j]&bits[:,(j+1)%L],-1,1)
rng=np.random.default_rng(11)
for t in range(4):
    V=unitary_group.rvs(2,random_state=t+3); K=V
    for _ in range(L-1): K=np.kron(K,V)
    u=K*cz[None,:]; u2=u@u
    f=lambda p: 1-abs(np.vdot(s:=blk(p[:4]+1j*p[4:],L,2),u2@s))
    r=min((minimize(f,rng.normal(size=8),method='BFGS',options=dict(gtol=1e-12)) for _ in range(25)),key=lambda r:r.fun)
    print("random V",t,f"{r.fun:.1e}",flush=True)
