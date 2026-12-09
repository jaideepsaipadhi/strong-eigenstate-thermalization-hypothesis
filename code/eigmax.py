import numpy as np, sys
h=float(sys.argv[2]); L=int(sys.argv[1]); N=2**L
s=np.arange(N); z=1-2*((s[:,None]>>np.arange(L))&1)
E=np.pi/4*(z*np.roll(z,-1,1)).sum(1)+h*z.sum(1)
psi=np.eye(N,dtype=complex)*np.exp(-1j*E)[None,:]   # U = K D ; build U columns
U=np.diag(np.exp(-1j*E)).astype(complex)
for j in range(L):  # left-multiply by kick on site j
    T=U.reshape(N//(2**(j+1)),2,2**j,N)
    a=T[:,0].copy(); b=T[:,1].copy(); T[:,0]=(a-1j*b)/np.sqrt(2); T[:,1]=(b-1j*a)/np.sqrt(2)
    U=T.reshape(N,N)
w,V=np.linalg.eig(U); th=np.angle(w); o=np.argsort(th); th=th[o]; V=V[:,o]
Z=z[:,0].astype(float)
best=0; i=0
while i<N:
    j=i+1
    while j<N and abs(th[j]-th[i])<1e-8: j+=1
    Q,_=np.linalg.qr(V[:,i:j]); M=Q.conj().T@(Z[:,None]*Q); ev=np.linalg.eigvalsh((M+M.conj().T)/2)
    best=max(best,np.abs(ev).max()); i=j
print('L=%d h=%.3f  max over eigenstates (incl. degenerate spaces) |<Z_0>| = %.4f'%(L,h,best),flush=True)
