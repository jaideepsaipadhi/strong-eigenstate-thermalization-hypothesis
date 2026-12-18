import numpy as np
from scipy.stats import unitary_group
from scipy.optimize import minimize
from scipy.linalg import expm
X=np.array([[0,1],[1,0]]);Z=np.diag([1,-1])
V=expm(-1j*0.45*X)@expm(-1j*0.3*Z)@expm(-1j*0.2*X)
L=12;n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1
cz=np.ones(n)
for j in range(L): cz*=np.where(bits[:,j]&bits[:,(j+1)%L],-1,1)
def Uap(v,p):
    for _ in range(p):
        v=(cz*v).reshape([2]*L)
        for q in range(L): v=np.moveaxis(np.tensordot(V,v,axes=([1],[q])),0,q)
        v=v.reshape(-1)
    return v
def blk(A,k):
    psi=A
    for _ in range(L//k-1): psi=np.kron(psi,A)
    return psi/np.linalg.norm(psi)
rng=np.random.default_rng(8)
for k in ():
  for p in (1,2,3,4,6):
    d=2**k
    f=lambda x: 1-abs(np.vdot(s:=blk(x[:d]+1j*x[d:],k),Uap(s,p)))
    r=min((minimize(f,rng.normal(size=2*d),method='L-BFGS-B') for _ in range(6)),key=lambda r:r.fun)
    print("k",k,"p",p,f"{r.fun:.1e}",flush=True)
print("check")
d=16
for t in range(4):
    f=lambda x: 1-abs(np.vdot(s:=blk(x[:d]+1j*x[d:],4),Uap(s,2)))
    r=minimize(f,rng.normal(size=2*d),method='L-BFGS-B')
    A=r.x[:d]+1j*r.x[d:];A/=np.linalg.norm(A)
    print(f"{r.fun:.1e}","middle schmidt",np.round(np.linalg.svd(A.reshape(4,4),compute_uv=False),3),"cut1",np.round(np.linalg.svd(A.reshape(2,8),compute_uv=False),3))
