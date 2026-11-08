import numpy as np
from dephaser import block_channel
from mt_norm import kron, I, X
import numpy.linalg as la
rng=np.random.default_rng(5)
def W_block(l,h):
    N=2**l; idx=np.arange(N); bits=(idx[:,None]>>(l-1-np.arange(l)))&1; z=1-2*bits
    E=np.pi/4*(z[:,:-1]*z[:,1:]).sum(1)+h*z.sum(1)
    return kron([np.cos(np.pi/4)*I-1j*np.sin(np.pi/4)*X]*l)@np.diag(np.exp(-1j*E))
def surv(Phi,P,k):
    rho=P/len(P)
    for _ in range(k-1): rho=P@Phi(rho)@P
    return np.real(np.trace(rho))
h=0.6
for l in (4,6,8):
    Phi=block_channel(l,h); W=W_block(l,h)
    ev,vecs=la.eig(W); ang=np.angle(ev); o=np.argsort(ang)
    r=2**l//8
    V=vecs[:,o[:r]]; Q,_=la.qr(V); Ps=Q@Q.conj().T
    A=rng.normal(size=(2**l,2**l))+1j*rng.normal(size=(2**l,2**l)); Qr,_=la.qr(A); Pr=Qr[:,:r]@Qr[:,:r].conj().T
    p=r/2**l
    for k in (2,4,6,8):
        print(f"l={l} k={k}: p={p:.3f} spectral-window={surv(Phi,Ps,k):.3e}  random={surv(Phi,Pr,k):.3e}  p*4^-(k-1)={p*4.0**-(k-1):.3e}  p^k={p**k:.3e}",flush=True)
