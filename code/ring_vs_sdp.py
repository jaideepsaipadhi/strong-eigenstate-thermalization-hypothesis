# Compare SDP bound at window n with max |<Z1Z2>| over momentum eigenstates on rings L=n+2 (which are feasible points).
import numpy as np, sys
from mt_norm import U_kim
for L in map(int,sys.argv[1:]):
    U=U_kim(L,np.pi/4,np.pi/4,0.3); d=2**L; idx=np.arange(d)
    sh=((idx<<1)|(idx>>(L-1)))&(d-1); T=np.zeros((d,d)); T[sh,idx]=1
    z=1-2*(idx&1); z1=1-2*((idx>>1)&1); O=np.diag(z*z1).astype(complex)
    best=0
    w,V=np.linalg.eig(T)
    for K in range(L):
        P=V[:,np.abs(w-np.exp(2j*np.pi*K/L))<1e-8]; P,_=np.linalg.qr(P)
        ev,W=np.linalg.eig(P.conj().T@U@P); ph=np.angle(ev); Ok=P.conj().T@O@P
        for p in np.unique(np.round(ph,6)):
            S,_=np.linalg.qr(W[:,np.abs(ph-p)<1e-6]); best=max(best,np.abs(np.linalg.eigvalsh(S.conj().T@Ok@S)).max())
    print(f"L={L} (window n={L-2}): max |<Z1Z2>| over eigenstates = {best:.4f}")
