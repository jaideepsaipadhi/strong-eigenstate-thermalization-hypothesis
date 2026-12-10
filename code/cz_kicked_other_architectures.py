# Does the CZ-type entangler give exact structure in other architectures, for a Haar-random single-qubit gate M?
#  (a) brickwork:  U = M^L D_odd M^L D_even     (b) kicked on a 2-leg ladder (ring of 2x4 = 8 sites, all bonds)   (c) kicked ring (reference)
import numpy as np
from scipy.stats import unitary_group
from scipy.optimize import minimize
rng=np.random.default_rng(12);M=unitary_group.rvs(2,random_state=rng);M/=np.sqrt(np.linalg.det(M))
L=8;D=2**L;idx=np.arange(D);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
K=np.array([[1.]],complex)
for j in range(L):K=np.kron(K,M)
def diag(bonds,J=np.pi/4):return np.exp(-1j*J*sum(zs[:,a]*zs[:,c] for a,c in bonds))
ring=[(j,(j+1)%L) for j in range(L)];even=[b for b in ring if b[0]%2==0];odd=[b for b in ring if b[0]%2==1]
lad=[(j,(j+1)%4) for j in range(4)]+[(4+j,4+(j+1)%4) for j in range(4)]+[(j,4+j) for j in range(4)]     # 2x4 ladder, periodic legs, sites 0-3 / 4-7
sq=[(4*r+c,4*r+(c+1)%4) for r in range(2) for c in range(4)]+[(c,4+c) for c in range(4)]*2                 # 2x4 torus (vertical bonds doubled)
models={'kicked ring (reference)':K*diag(ring)[None,:],'brickwork ring':(K*diag(odd)[None,:])@(K*diag(even)[None,:]),'kicked 2-leg ladder (degree 3)':K*diag(lad)[None,:],'kicked 2x4 torus (degree 4)':K*diag(sq)[None,:]}
def big(mu,k):
    ang=np.sort(np.angle(mu**k*np.exp(0.3j)));run=1;bg=1
    for a_,b_ in zip(ang[:-1],ang[1:]):
        run=run+1 if b_-a_<1e-8 else 1;bg=max(bg,run)
    return bg
def search(U,k,bs,nr=4):
    n=2**bs;Uk=np.linalg.matrix_power(U,k)
    def f(x):
        a=x[:n]+1j*x[n:];a/=np.linalg.norm(a);q=np.array([1.+0j])
        for m in range(L//bs):q=np.kron(q,a)
        return -abs(np.vdot(q,Uk@q))
    r=np.random.default_rng(1);return max(-minimize(f,r.normal(size=2*n),method='BFGS').fun for _ in range(nr))
for nm,U in models.items():
    mu=np.linalg.eigvals(U)
    print('%-32s largest degeneracy of U^k, k=1..4: %s ; best block-product |<psi|U^k|psi>|: k=1,b=2: %.3f  k=2,b=2: %.3f  k=2,b=4: %.3f'%(nm,[big(mu,k) for k in (1,2,3,4)],search(U,1,2),search(U,2,2),search(U,2,4,3)),flush=True)
