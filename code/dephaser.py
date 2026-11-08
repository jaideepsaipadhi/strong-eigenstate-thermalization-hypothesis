import numpy as np
from mt_norm import U_kim, kron, I, X, Z
rng=np.random.default_rng(3)
def full_surv(l,k,h,Pb):
    t=k-1; n=l+2*t; U=U_kim(n,np.pi/4,np.pi/4,h); off=t
    P=kron([I]*off+[Pb]+[I]*(n-off-l))
    rho=P/2**n
    for _ in range(t):
        rho=U@rho@U.conj().T; rho=P@rho@P
    return np.real(np.trace(rho))
def block_channel(l,h):
    N=2**l; idx=np.arange(N); bits=(idx[:,None]>>(l-1-np.arange(l)))&1; z=1-2*bits
    E=np.pi/4*(z[:,:-1]*z[:,1:]).sum(1) + h*z.sum(1)
    V=np.diag(np.exp(-1j*E)); K=kron([np.cos(np.pi/4)*I-1j*np.sin(np.pi/4)*X]*l)
    Zs=[kron([Z if i==j else I for i in range(l)]) for j in range(l)]
    def deph(r,j): return 0.5*(r+Zs[j]@r@Zs[j])
    def Phi(r):
        r=V@r@V.conj().T; r=deph(r,0); r=deph(r,l-1); return K@r@K.conj().T
    return Phi
def chan_surv(l,k,h,Pb):
    Phi=block_channel(l,h); rho=Pb/2**l
    for _ in range(k-1):
        rho=Pb@Phi(rho)@Pb
    return np.real(np.trace(rho))
def randproj(l,r):
    A=rng.normal(size=(2**l,2**l))+1j*rng.normal(size=(2**l,2**l)); Q,_=np.linalg.qr(A); V=Q[:,:r]; return V@V.conj().T
for h in (0.0,0.6):
  for l in (1,2,3):
    for k in (2,3,4,5):
      if l+2*(k-1)>11: continue
      Pb=randproj(l,max(1,2**l//4))
      a=full_surv(l,k,h,Pb); b=chan_surv(l,k,h,Pb)
      print(f"h={h} l={l} k={k}: full={a:.6f} channel={b:.6f} diff={abs(a-b):.1e}",flush=True)
