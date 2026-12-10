import numpy as np,sys
from scipy.stats import unitary_group
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex);Y=1j*X@Z;I=np.eye(2)
def run(L,seed,uniform):
    rng=np.random.default_rng(seed);n=L//2
    Ms=[unitary_group.rvs(2,random_state=rng) for _ in range(n)]
    if uniform:Ms=[Ms[0]]*n
    Ms=Ms*2;K=np.array([[1.]],complex)
    for j in range(L):K=np.kron(K,Ms[j]/np.sqrt(np.linalg.det(Ms[j])))
    D=2**L;idx=np.arange(D);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
    d=np.exp(-1j*np.pi/4*(zs*np.roll(zs,-1,1)).sum(1));U=K*d[None,:];c=(-1j)**L
    w,V=np.linalg.eig(U@U);sel=abs(w-c)<1e-7;B,_=np.linalg.qr(V[:,sel]);dim=B.shape[1]
    def op(ps):
        O=np.array([[1.]],complex)
        for j in range(L):O=np.kron(O,ps.get(j,I))
        return O
    out=[]
    for nm,ps in (('Z0',{0:Z}),('X0',{0:X}),('Z0Z1',{0:Z,1:Z}),('X0X1',{0:X,1:X}),('Y0Z1',{0:Y,1:Z}),('X0X3',{0:X,3:X})):
        ev=np.linalg.eigvalsh(B.conj().T@op(ps)@B);out.append('%s %.2f'%(nm,max(abs(ev))))
    print('L=%d %s dim P=%d ; max |eig| of P A P:'%(L,'uniform gate' if uniform else 'half-periodic random gates',dim),', '.join(out),' (random-subspace scale %.2f)'%(2*np.sqrt(dim/D)))
for L in (6,8,10):
    run(L,5,False);run(L,5,True)
