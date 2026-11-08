import numpy as np, sys
from mt_norm import U_kim, kron, I, Z
rng=np.random.default_rng(1)
def surv(l,tau,k,h,P_block):
    tmax=(k-1)*tau; n=l+2*tmax
    U=U_kim(n,np.pi/4,np.pi/4,h); off=tmax
    P=kron([I]*off+[P_block]+[I]*(n-off-l))
    X=P.copy(); Ut=np.eye(2**n)
    Us=np.linalg.matrix_power(U,tau)
    for j in range(1,k):
        Ut=Us@Ut; X=(Ut.conj().T@P@Ut)@X
    return np.real(np.trace(X.conj().T@X))/2**n
def randproj(l,r):
    A=rng.normal(size=(2**l,2**l))+1j*rng.normal(size=(2**l,2**l)); Q,_=np.linalg.qr(A); V=Q[:,:r]; return V@V.conj().T
for h in (0.0,0.6):
  for (l,tau,k) in [(1,2,2),(1,2,3),(1,1,4),(2,2,3),(1,2,4)]:
    if l+2*(k-1)*tau>10: continue
    up=np.diag([1.,0.]) if l==1 else kron([np.diag([1.,0.])]*l)
    p=1/2**l
    s_up=surv(l,tau,k,h,up)
    s_r=np.mean([surv(l,tau,k,h,randproj(l,1)) for _ in range(3)])
    print(f"h={h} l={l} tau={tau} k={k}: p^k={p**k:.4g}  allup={s_up:.4g}  rand={s_r:.4g}",flush=True)
