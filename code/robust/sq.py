import numpy as np
from scipy.optimize import minimize
from scipy.linalg import expm
X=np.array([[0,1],[1,0]]);Z=np.diag([1,-1])
V=expm(-1j*0.45*X)@expm(-1j*0.3*Z)@expm(-1j*0.2*X)
R=C=4;N=R*C;n=2**N;idx=np.arange(n);bits=(idx[:,None]>>np.arange(N)).astype(np.int8)&1
s=lambda r,c:(r%R)*C+(c%C)
E=[(s(r,c),s(r,c+1)) for r in range(R) for c in range(C)]+[(s(r,c),s(r+1,c)) for r in range(R) for c in range(C)]
cz=np.ones(n)
for a,b in E: cz*=np.where(bits[:,a]&bits[:,b],-1,1)
def Uap(v,p):
    for _ in range(p):
        v=(cz*v).reshape([2]*N)
        for q in range(N): v=np.moveaxis(np.tensordot(V,v,axes=([1],[q])),0,q)
        v=v.reshape(-1)
    return v
groups=[(s(r,c),s(r,c+1)) for r in range(R) for c in (0,2)]
def st(A):
    amp=np.ones(n,complex)
    for g in groups: amp*=A[bits[:,g[0]]+2*bits[:,g[1]]]
    return amp/np.linalg.norm(amp)
rng=np.random.default_rng(3)
for p in (1,2,3,4):
    f=lambda x: 1-abs(np.vdot(v:=st(x[:4]+1j*x[4:]),Uap(v,p)))
    r=min((minimize(f,rng.normal(size=8),method='L-BFGS-B') for _ in range(5)),key=lambda r:r.fun)
    print("2D dimer p",p,f"{r.fun:.1e}",flush=True)
