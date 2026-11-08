# h=0 scar test: within each degenerate eigenspace of U0 (momentum K=0),
# maximise a local observable O=Z0 Z1 (thermal value 0). Persistent max>0 => non-thermal limits at h=0.
import numpy as np, sys
from mt_norm import U_kim
for L in map(int,sys.argv[1:] or [6,8,10,12]):
    U=U_kim(L,np.pi/4,np.pi/4,0.0); d=2**L
    idx=np.arange(d); sh=((idx<<1)|(idx>>(L-1)))&(d-1)
    T=np.zeros((d,d)); T[sh,idx]=1
    w,V=np.linalg.eig(T); P=V[:,np.abs(w-1)<1e-8]; P,_=np.linalg.qr(P)
    Uk=P.conj().T@U@P; ev,W=np.linalg.eig(Uk)
    z=1-2*((idx>>0)&1); z1=1-2*((idx>>1)&1); O=np.diag(z*z1)
    Ok=P.conj().T@O@P; best=0; ph=np.angle(ev)
    for p in np.unique(np.round(ph,6)):
        S=W[:,np.abs(ph-p)<1e-6]; S,_=np.linalg.qr(S)
        best=max(best,np.abs(np.linalg.eigvalsh(S.conj().T@Ok@S)).max())
    print(L,"distinct quasienergies",len(np.unique(np.round(ph,6))),"dimK0",P.shape[1],"max|<Z0Z1>|",round(best,4))
