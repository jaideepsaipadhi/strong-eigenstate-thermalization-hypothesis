import numpy as np,sys
from scipy.linalg import expm
h=float(sys.argv[1])
X=np.array([[0,1],[1,0]],complex);ux=expm(-1j*np.pi/4*X)
for L in (4,6,8,10,7,9):
    D=2**L;idx=np.arange(D);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
    d=np.exp(-1j*(np.pi/4*(zs*np.roll(zs,-1,1)).sum(1)+h*zs.sum(1)));K=np.array([[1.]],complex)
    for j in range(L):K=np.kron(K,ux)
    mu=np.linalg.eigvals(K*d[None,:]);m2=mu**2
    # largest exact degeneracy of U^2
    ang=np.sort(np.angle(m2*np.exp(0.3j)));best=1;run=1
    for a,b in zip(ang[:-1],ang[1:]):
        run=run+1 if b-a<1e-8 else 1;best=max(best,run)
    tgt=(-1)**(L//2) if L%2==0 else None
    n_t=int((np.abs(m2-tgt)<1e-7).sum()) if tgt is not None else 0
    print('L=%2d h=%.2f: dim ker(U^2 - (-1)^(L/2)) = %4d   (2^(L/2) = %s) ; largest degeneracy of U^2 anywhere = %d'%(L,h,n_t,2**(L//2) if L%2==0 else '-',best))
