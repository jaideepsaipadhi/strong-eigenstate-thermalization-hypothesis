# Sublattice-chiral class: U = (prod M_j) exp(-i sum J_j Z_j Z_{j+1}); M_odd = rotation about an equatorial axis, M_even arbitrary.
# Claim: (M C) U (M C)^-1 = U^-1 with C = prod_even q_j prod_odd Z_j, for ANY couplings; dim ker(U^2-1) >= 2^(L/2) when L = 0 mod 4 (half-periodic data).
import numpy as np,sys,time
from scipy.stats import unitary_group
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex);Y=1j*X@Z;I=np.eye(2)
def run(L,seed,uniformJ):
    rng=np.random.default_rng(seed);n=L//2
    Js=np.full(L,rng.uniform(0.3,1.2)) if uniformJ else np.tile(rng.uniform(0.3,1.2,n),2)
    Me=unitary_group.rvs(2,random_state=rng);Me/=np.sqrt(np.linalg.det(Me))
    th=rng.uniform(0,6);b=rng.uniform(0.3,1.2);Mo=expm(-1j*b*(np.cos(th)*X+np.sin(th)*Y))
    K=np.array([[1.]],complex)
    for j in range(L):K=np.kron(K,Me if j%2==0 else Mo)
    D=2**L;idx=np.arange(D);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
    d=np.exp(-1j*(Js*zs*np.roll(zs,-1,1)).sum(1));U=K*d[None,:]
    t=time.time();w,V=np.linalg.eig(U);sel=abs(w**2-1)<1e-7;dim=int(sel.sum())
    line='L=%d %s J: dim ker(U^2-1) = %d (2^(L/2)=%d); eig +1: %d, -1: %d'%(L,'uniform' if uniformJ else 'half-periodic random',dim,2**n,(abs(w-1)<1e-7).sum(),(abs(w+1)<1e-7).sum())
    if dim:
        B,_=np.linalg.qr(V[:,sel])
        def op(ps):
            O=np.array([[1.]],complex)
            for j in range(L):O=np.kron(O,ps.get(j,I))
            return O
        out=[]
        for nm,ps in (('Z0',{0:Z}),('Z1',{1:Z}),('X1',{1:X}),('Z0Z1',{0:Z,1:Z}),('Z0Z2',{0:Z,2:Z})):
            out.append('%s %.2f'%(nm,abs(np.linalg.eigvalsh(B.conj().T@op(ps)@B)).max()))
        line+=' ; max|eig| P A P: '+', '.join(out)+' (random scale %.2f)'%(2*np.sqrt(dim/D))
    print(line,' [%.0fs]'%(time.time()-t),flush=True)
for L in ():
    run(L,1,True);run(L,2,False)
pass
if len(sys.argv)>1:run(12,1,True)
