import numpy as np
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);ux=expm(-1j*np.pi/4*X);rng=np.random.default_rng(7)
def big(L,hs,Js,b=np.pi/4):
    D=2**L;idx=np.arange(D);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
    d=np.exp(-1j*((Js*zs*np.roll(zs,-1,1)).sum(1)+(hs*zs).sum(1)));u=expm(-1j*b*X);K=np.array([[1.]],complex)
    for j in range(L):K=np.kron(K,u)
    mu=np.linalg.eigvals(K*d[None,:]);ang=np.sort(np.angle(mu**2*np.exp(0.3j)));run=1;bg=1
    for a_,b_ in zip(ang[:-1],ang[1:]):
        run=run+1 if b_-a_<1e-8 else 1;bg=max(bg,run)
    return bg
L=8;J0=np.full(L,np.pi/4)
cases=[('uniform h = 1.1 (reference)',np.full(L,1.1),J0,np.pi/4),
 ('two-sublattice fields (h_even, h_odd) = (1.1, 0.37)',np.tile([1.1,0.37],L//2),J0,np.pi/4),
 ('period-4 fields (random 4 values)',np.tile(rng.uniform(0,3,4),L//4),J0,np.pi/4),
 ('fields with h_{j+L/2} = h_j only',np.tile(rng.uniform(0,3,L//2),2),J0,np.pi/4),
 ('fully random fields',rng.uniform(0,3,L),J0,np.pi/4),
 ('uniform h, Ising coupling J = 0.6 (not self-dual)',np.full(L,1.1),np.full(L,0.6),np.pi/4),
 ('uniform h, kick b = 0.6 (not self-dual), J = pi/4',np.full(L,1.1),J0,0.6),
 ('uniform h, kick b = pi/4, J = 0.6 with open check',np.full(L,1.1),np.full(L,0.6),np.pi/4)]
for nm,hs,Js,b in cases[:-1]:print('L=8  %-55s largest degeneracy of U^2: %d'%(nm,big(L,hs,Js,b)))
