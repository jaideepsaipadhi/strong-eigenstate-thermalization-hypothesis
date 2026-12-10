# General chiral class: U = exp(-i H1) exp(-i H2), H1, H2 ARBITRARY local Hamiltonians odd under C = prod_even X_j prod_odd Z_j,
# invariant under translation by L/2.  Claim: dim ker(U^2 - 1) >= |tr(T^{L/2} C)| = 2^(L/2)  (L = 0 mod 4).
import numpy as np,itertools
from scipy.linalg import expm
P={'I':np.eye(2,dtype=complex),'X':np.array([[0,1],[1,0]],complex),'Y':np.array([[0,-1j],[1j,0]]),'Z':np.diag([1.,-1]).astype(complex)}
def op(L,d):
    O=np.array([[1.]],complex)
    for j in range(L):O=np.kron(O,P[d.get(j%L,'I')])
    return O
def parity(j,p):   # sign under conjugation by C
    if p=='I':return 1
    return (-1 if p in 'YZ' else 1) if j%2==0 else (-1 if p in 'XY' else 1)
def randH(L,rng,unit,maxbody):
    H=np.zeros((2**L,2**L),complex);n=L//2;terms=0
    for j0 in range(unit):
        for body in range(1,maxbody+1):
            for ps in itertools.product('XYZ',repeat=body):
                if np.prod([parity(j0+k,p) for k,p in enumerate(ps)])!=-1:continue
                c=rng.normal()*0.5/body
                for rep in range(L//unit):
                    H+=c*op(L,{(j0+k+rep*unit)%L:p for k,p in enumerate(ps)})
                terms+=1
    return H,terms
rng=np.random.default_rng(7)
for L,unit,maxbody,label in ((8,2,3,'period-2 couplings, up to 3-body'),(8,4,3,'half-ring-periodic random couplings, up to 3-body'),(8,2,2,'period-2, up to 2-body'),(6,2,3,'L=6 control (L not multiple of 4)')):
    H1,t1=randH(L,rng,unit,maxbody);H2,t2=randH(L,rng,unit,maxbody)
    assert np.allclose(H1,H1.conj().T)
    U=expm(-1j*H1)@expm(-1j*H2);w,V=np.linalg.eig(U);sel=abs(w**2-1)<1e-7
    line='L=%d %s (%d+%d independent random term types): dim ker(U^2-1)=%d (+1: %d, -1: %d), 2^(L/2)=%d'%(L,label,t1,t2,sel.sum(),(abs(w-1)<1e-7).sum(),(abs(w+1)<1e-7).sum(),2**(L//2))
    if sel.sum():
        B,_=np.linalg.qr(V[:,sel]);out=[]
        for nm,d in (('X1',{1:'X'}),('Y1',{1:'Y'}),('Z1',{1:'Z'}),('X0',{0:'X'}),('Z0',{0:'Z'}),('Z0Z2',{0:'Z',2:'Z'}),('Z0Z1',{0:'Z',1:'Z'})):
            out.append('%s %.2f'%(nm,abs(np.linalg.eigvalsh(B.conj().T@op(L,d)@B)).max()))
        line+='\n     max |eig| of P A P: '+', '.join(out)+'   (random-subspace scale %.2f)'%(2*np.sqrt(sel.sum()/2**L))
    print(line)
