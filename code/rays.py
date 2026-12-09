import numpy as np, itertools
h=1.1; D=3; wmax=3; n=wmax+2*D; N=2**n
I2=np.eye(2); X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]]); Zm=np.diag([1.,-1]).astype(complex)
P={'I':I2,'X':X,'Y':Y,'Z':Zm}
zd=np.array([[1-2*((s>>(n-1-k))&1) for k in range(n)] for s in range(N)])
E=np.pi/4*(zd[:,:-1]*zd[:,1:]).sum(1)+h*zd.sum(1)
K=np.array([[1]],complex); kick=(I2-1j*X)/np.sqrt(2)
for _ in range(n): K=np.kron(K,kick)
U=K@np.diag(np.exp(-1j*E)); Ud=U.conj().T
perm_shift=lambda O,k: None
def place(s,off):
    lab=['I']*n
    for i,c in enumerate(s): lab[off+i]=c
    O=np.array([[1.]],complex)
    for c in lab: O=np.kron(O,P[c])
    return O
found=[]
for w in range(1,wmax+1):
    for s in itertools.product('IXYZ',repeat=w):
        if s[0]=='I' or s[-1]=='I': continue
        s=''.join(s)
        for side,off,shift in (('Phi-',D,+1),('Phi+',D,-1)):   # Phi_- = T^{-1} tau : place sigma at right end; Phi_+ at left end
            sig=place(s,off); O=sig.copy(); ok=True
            for d in range(1,D+1):
                O=Ud@O@U   # tau
                # shift by T^{-1} (left) or T (right): implement by re-placing: compare instead sigma shifted by +d / -d
                sig_d=place(s,off+shift*d) if 0<=off+shift*d and off+shift*d+w<=n else None
                if sig_d is None: ok=False;break
                # {T^{-d} tau^d sigma, sigma} = 0  <=>  {tau^d sigma, T^{d} sigma} = 0
                if np.abs(O@sig_d+sig_d@O).max()>1e-9: ok=False;break
            if ok: found.append((side,s))
print('exact light-cone rays (checked d=1..%d) among strings of width <= %d at h=%.2f:'%(D,wmax,h)); print(found)
