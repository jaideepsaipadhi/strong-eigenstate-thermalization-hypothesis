import numpy as np, scipy.linalg as sla, sys
from commutant import ring_ops
for L in [int(a) for a in sys.argv[1:]]:
    U0,Zt,T=ring_ops(L); N=2**L; zd=np.real(np.diag(Zt)).astype(int)
    S=np.where(zd==0)[0]; out=np.where(zd!=0)[0]
    u,s,vh=np.linalg.svd(U0[np.ix_(out,S)],full_matrices=True); K=vh[(s>1e-9).sum():].conj().T
    W=np.zeros((N,K.shape[1]),complex); W[S]=K                      # U0-invariant subspace inside m=0
    A=W.conj().T@U0@W; w,v=np.linalg.eig(A); W=W@v; W,_=np.linalg.qr(W)
    # check: eigenvectors of U_h at h=0.6
    Uh=U0@np.diag(np.exp(-0.6j*np.real(np.diag(Zt))))
    lam=np.diag(W.conj().T@Uh@W); res=np.linalg.norm(Uh@W-W*lam)
    z=1-2*((np.arange(N)[:,None]>>(L-1-np.arange(L)))&1)
    zz=np.diag(np.mean([z[:,j]*z[:,(j+1)%L] for j in range(L)],axis=0))
    ph=np.round(np.angle(lam),6)
    print(f"L={L}: dim={W.shape[1]} (C_L/2), eigen-residual at h=0.6: {res:.1e}; eigenphases {sorted(set(ph))}")
    for p in sorted(set(ph)):
        Wp=W[:,ph==p]; Wp,_=np.linalg.qr(Wp)
        e=np.linalg.eigvalsh(Wp.conj().T@zz@Wp)
        print(f"   phase {p:+.3f}: block dim {Wp.shape[1]:4d}   avg <Z_jZ_j+1> ranges over block from {e[0]:+.4f} to {e[-1]:+.4f}  (thermal 0, typical ~{2**(-L/2):.3f})")
