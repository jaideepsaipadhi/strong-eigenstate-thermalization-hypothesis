import numpy as np,sys,time
from scipy.linalg import expm
h=float(sys.argv[1]);Ls=[int(x) for x in sys.argv[2].split(',')]
X=np.array([[0,1],[1,0]],complex);ux=expm(-1j*np.pi/4*X)
def cnt(a,tol=1e-8):
    a=np.sort(np.mod(a,2*np.pi));g=np.diff(np.concatenate([a,[a[0]+2*np.pi]]));return int((g<tol).sum())
for L in Ls:
    t=time.time();D=2**L;idx=np.arange(D);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
    d=np.exp(-1j*(np.pi/4*(zs*np.roll(zs,-1,1)).sum(1)+h*zs.sum(1)));K=np.array([[1.]],complex)
    for j in range(L):K=np.kron(K,ux)
    mu=np.linalg.eigvals(K*d[None,:]);th=np.angle(mu);base=cnt(th)
    print('L=%2d h=%.2f  coincidences in spec(U): %4d ; extra coincidences in spec(U^p), p=2..6:'%(L,h,base),[cnt(p*th)-base for p in range(2,7)],' (%.0fs)'%(time.time()-t),flush=True)
