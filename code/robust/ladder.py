import numpy as np
from scipy.stats import unitary_group
from scipy.optimize import minimize
C=4;N=2*C;n=2**N;idx=np.arange(n);bits=(idx[:,None]>>np.arange(N))&1
site=lambda r,c: r*C+(c%C)
E=[(site(r,c),site(r,c+1)) for r in (0,1) for c in range(C)]+[(site(0,c),site(1,c)) for c in range(C)]
cz=np.ones(n)
for a,b in E: cz*=np.where(bits[:,a]&bits[:,b],-1,1)
def state_from_blocks(blocks,groups):
    # groups: list of site tuples; blocks: same block state for each
    psi=np.zeros(n,complex); 
    amp=np.ones(n,complex)
    for g in groups:
        k=sum(bits[:,s]<<i for i,s in enumerate(g)); amp*=blocks[k]
    return amp/np.linalg.norm(amp)
rng=np.random.default_rng(1)
rung=[(site(0,c),site(1,c)) for c in range(C)]
leg=[(site(r,c),site(r,c+1)) for r in (0,1) for c in (0,2)]
square=[(site(0,c),site(1,c),site(0,c+1),site(1,c+1)) for c in (0,2)]
for t in range(2):
    V=unitary_group.rvs(2,random_state=t+4);K=V
    for _ in range(N-1):K=np.kron(K,V)
    U=K*cz[None,:]
    for nm,g,d in (("rung",rung,4),("leg",leg,4),("plaq",square,16)):
        for p in (1,2,3,4):
            Up=np.linalg.matrix_power(U,p)
            f=lambda x: 1-abs(np.vdot(s:=state_from_blocks(x[:d]+1j*x[d:],g),Up@s))
            r=min((minimize(f,rng.normal(size=2*d),method='BFGS') for _ in range(10)),key=lambda r:r.fun)
            print(t,nm,p,f"{r.fun:.1e}",flush=True)
