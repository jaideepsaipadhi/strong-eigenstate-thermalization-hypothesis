import numpy as np, galois
k=8; F=galois.GF(2**k); Q=2**k; g0=F.primitive_element
els=F(np.arange(Q))
trtab=np.array([int(np.sum(np.array([ (F(x)**(2**i)) for i in range(k)]).view(np.ndarray))%2) if False else 0 for x in range(Q)])
# trace via galois: use field trace by repeated squaring
def tr(x): 
    s=F(0); y=F(x)
    for i in range(k): s+=y; y=y*y
    return int(s)
trtab=np.array([tr(x) for x in range(Q)])
mul=np.array(F(np.arange(Q))[:,None]*F(np.arange(Q))[None,:],dtype=int)
rng=np.random.default_rng(3)
for m in [1,3,5,15,17]:
    zeta=g0**m; T=(Q-1)//m
    zp=[F(1)]
    for t in range(T-1): zp.append(zp[-1]*zeta)
    zp=np.array([int(z) for z in zp]); zinv=np.array([int(F(z)**-1) for z in zp])
    P=np.zeros((Q,Q))
    for y in range(Q): P[mul[int(zeta),y],y]=1
    w,Vv=np.linalg.eig(P)
    lab=np.round(np.angle(w),6)
    for trial in range(2):
        a=int(rng.integers(1,Q)); b=int(rng.integers(1,Q))
        O=np.zeros((Q,Q))
        for y in range(Q): O[y^a,y]=(-1)**trtab[mul[b,y]]
        worst=0
        for val in np.unique(lab):
            idx=np.where(lab==val)[0]; B,_=np.linalg.qr(Vv[:,idx]); worst=max(worst,np.linalg.norm(B.conj().T@O@B,2))
        # orbit sums S(w) for w=(wx,wz): sum_t (-1)^{Tr(wx * zinv_t * b) + Tr(zp_t * a * wz)}
        Xb=mul[zinv,b]          # T values  zeta^{-t} b
        Za=mul[zp,a]            # zeta^t a
        A1=trtab[mul[:,Xb]]     # Q x T : Tr(wx * zeta^{-t} b)
        A2=trtab[mul[:,Za]]     # Q x T : Tr(wz * zeta^t a)
        S=((-1.0)**A1)@((-1.0)**A2).T  # S[wx,wz] = sum_t (-1)^{A1+A2}
        r=(S/T).ravel()
        bounds={kk:(2.0**(-k)*np.sum(r**(2*kk)))**(1/(2*kk)) for kk in [1,2,4,8,16]}
        print(f"m={m} T={T}: actual max||P_E O P_E||={worst:.4f}  Theorem-U bounds: "+", ".join(f"k={kk}:{v:.3f}" for kk,v in bounds.items()),flush=True)
