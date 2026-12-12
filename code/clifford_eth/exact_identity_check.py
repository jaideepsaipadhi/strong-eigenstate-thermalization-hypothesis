import numpy as np
exec(open('tu.py').read().split("rng=np.random")[0])
rng=np.random.default_rng(5)
for m in [1,5,17]:
    zeta=g0**m; T=(Q-1)//m
    P=np.zeros((Q,Q))
    for y in range(Q): P[mul[int(zeta),y],y]=1
    a=int(rng.integers(1,Q)); b=int(rng.integers(1,Q))
    O=np.zeros((Q,Q))
    for y in range(Q): O[y^a,y]=(-1)**trtab[mul[b,y]]
    Ob=np.zeros((Q,Q)); Pt=np.eye(Q)
    for t in range(T): Ob+=Pt@O@Pt.T; Pt=P@Pt
    Ob/=T
    w,V=np.linalg.eig(P); lab=np.round(np.angle(w),6); worst=0
    for val in np.unique(lab):
        idx=np.where(lab==val)[0]; B,_=np.linalg.qr(V[:,idx]); worst=max(worst,np.linalg.norm(B.conj().T@O@B,2))
    print(f"m={m}: max_E||P_E O P_E||={worst:.6f}  ||O_bar||={np.linalg.norm(Ob,2):.6f}")
