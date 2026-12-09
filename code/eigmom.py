import numpy as np, sys
h=float(sys.argv[2]); L=int(sys.argv[1]); N=2**L
s=np.arange(N); z=1-2*((s[:,None]>>np.arange(L))&1)
E=np.pi/4*(z*np.roll(z,-1,1)).sum(1)+h*z.sum(1)
U=np.diag(np.exp(-1j*E)).astype(complex)
for j in range(L):
    T=U.reshape(N//(2**(j+1)),2,2**j,N); a=T[:,0].copy(); b=T[:,1].copy(); T[:,0]=(a-1j*b)/np.sqrt(2); T[:,1]=(b-1j*a)/np.sqrt(2); U=T.reshape(N,N)
rot=((s<<1)|(s>>(L-1)))&(N-1)          # cyclic shift
best=0
for k in range(L):
    # momentum projector basis
    ph=np.exp(2j*np.pi*k/L)
    P=np.zeros((N,N),complex); 
    v=np.eye(N)
    # build projector sum_r ph^{-r} T^r / L
    idx=np.arange(N); Pm=np.zeros((N,N),complex)
    for r in range(L):
        Pm[idx,np.arange(N)]+=ph**(-r)/L; idx=rot[idx]
    w_,V=np.linalg.eigh((Pm+Pm.conj().T)/2); Q=V[:,w_>.5]
    Us=Q.conj().T@U@Q; ev,W=np.linalg.eig(Us); th=np.angle(ev); o=np.argsort(th); th=th[o]; W=Q@W[:,o]
    Zd=z[:,0].astype(float); i=0
    while i<len(th):
        j=i+1
        while j<len(th) and abs(th[j]-th[i])<1e-8: j+=1
        B,_=np.linalg.qr(W[:,i:j]); Mz=B.conj().T@(Zd[:,None]*B); best=max(best,np.abs(np.linalg.eigvalsh((Mz+Mz.conj().T)/2)).max()); i=j
print('L=%d h=%.3f worst momentum-eigenstate |<Z>| = %.4f'%(L,h,best),flush=True)
