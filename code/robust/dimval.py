import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex)
V=expm(-1j*0.45*X)@expm(-1j*0.3*Z)@expm(-1j*0.2*X); V=V/np.sqrt(np.linalg.det(V))
L=8;n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1;sg=1-2*bits
cz=np.ones(n)
for j in range(L): cz*=np.where(bits[:,j]&bits[:,(j+1)%L],-1,1)
K=V
for _ in range(L-1):K=np.kron(K,V)
U=K*cz[None,:];u2=U@U
def blk(A):
    p=A
    for _ in range(L//2-1):p=np.kron(p,A)
    return p/np.linalg.norm(p)
rng=np.random.default_rng(0)
f=lambda x:1-abs(np.vdot(s:=blk(x[:4]+1j*x[4:]),u2@s))
sols=[minimize(f,rng.normal(size=8),method='BFGS') for _ in range(20)]
XX=sum(sg[:,0]*0 for _ in [0])
def xxavg(v):
    t=0
    for j in range(L): t+=np.vdot(v,v[idx^(1<<j)^(1<<((j+1)%L))])
    return (t/L).real
seen=set()
for r in sols:
    if r.fun<1e-9:
        s=blk(r.x[:4]+1j*r.x[4:]);val=round((xxavg(s)+xxavg(U@s))/2,4)
        if val not in seen: seen.add(val);print("dimer avg <XX>",val)
