import numpy as np
from scipy.stats import unitary_group
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex);Y=1j*X@Z;I=np.eye(2)
def model(L,seed,uniform=False):
    rng=np.random.default_rng(seed);n=L//2
    Ms=[unitary_group.rvs(2,random_state=rng) for _ in range(n)]
    if uniform:Ms=[Ms[0]]*n
    Ms=[m/np.sqrt(np.linalg.det(m)) for m in Ms]*2;K=np.array([[1.]],complex)
    for j in range(L):K=np.kron(K,Ms[j])
    D=2**L;idx=np.arange(D);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
    d=np.exp(-1j*np.pi/4*(zs*np.roll(zs,-1,1)).sum(1));return K*d[None,:],zs,Ms
for L in (6,8):
    n=L//2;U,zs,Ms=model(L,5);c=(-1j)**L
    w,V=np.linalg.eig(U@U);B,_=np.linalg.qr(V[:,abs(w-c)<1e-7]);P=B@B.conj().T;dim=B.shape[1]
    # U eigenvalues inside P
    ev=np.linalg.eigvals(B.conj().T@U@B)/np.sqrt(c+0j);print('L=%d dim P=%d; U/sqrt(c) eigenvalues in P: +1 x%d, -1 x%d'%(L,dim,(abs(ev-1)<1e-6).sum(),(abs(ev+1)<1e-6).sum()))
    # antiparallel sector F
    anti=np.all(zs[:,:n]==-zs[:,n:],axis=1);print('   weight of P in F (tr P Pi_F): %.4f of dim F=%d'%(np.real(np.trace(P[np.ix_(anti,anti)])),anti.sum()))
    # pair parity operators commute with P?
    for j in range(n):
        pj=zs[:,j]*zs[:,j+n];print('   ||[P, Z_jZ_{j+n}]|| j=%d: %.2e'%(j,np.linalg.norm(P*pj[None,:]-pj[:,None]*P)),end='')
    print()
    # reduced operator of P on pair (0,n): partial trace over the rest
    T=P.reshape([2]*(2*L));perm=[0,n]+[k for k in range(L) if k not in (0,n)];perm2=perm+[L+k for k in perm]
    T=np.transpose(T,perm2).reshape(4,2**(L-2),4,2**(L-2));red=np.einsum('aibi->ab',T)
    print('   spectrum of tr_rest(P) on antipodal pair (0,n):',np.round(np.linalg.eigvalsh(red),3))
    T2=P.reshape([2]*(2*L));perm=[0,1]+[k for k in range(2,L)];T2=T2.reshape(4,2**(L-2),4,2**(L-2));red=np.einsum('aibi->ab',T2)
    print('   spectrum of tr_rest(P) on neighbour pair (0,1):',np.round(np.linalg.eigvalsh(red),3))
    # singlet product Omega in P?
    s=np.array([0,1,-1,0])/np.sqrt(2);Om=np.array([1.+0j])
    for j in range(n):Om=np.kron(Om,s)
    Om=Om.reshape([2,2]*n);Om=np.transpose(Om,[2*j for j in range(n)]+[2*j+1 for j in range(n)]).reshape(-1)
    print('   antipodal-singlet product: ||P Om||^2=%.6f, U Om = kappa Om residual %.1e'%(np.linalg.norm(P@Om)**2,np.linalg.norm(U@Om-np.vdot(Om,U@Om)*Om)))
