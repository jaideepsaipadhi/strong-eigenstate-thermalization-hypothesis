import numpy as np,sys,itertools
from scipy.linalg import expm
h=float(sys.argv[1]);L=int(sys.argv[2]);D=2**L
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex);Hd=np.array([[1,1],[1,-1]],complex)/np.sqrt(2)
ux=expm(-1j*np.pi/4*X);idx=np.arange(D);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits   # axis j = site j
d=np.exp(-1j*(np.pi/4*(zs*np.roll(zs,-1,1)).sum(1)+h*zs.sum(1)))
def ap(M,op,j):return np.moveaxis(np.tensordot(op,np.moveaxis(M,j,0),axes=(1,0)),0,j)
def U(v):
    M=(d*v).reshape([2]*L)
    for j in range(L):M=ap(M,ux,j)
    return M.reshape(-1)
def T(v):return v.reshape([2]*L).transpose([L-1]+list(range(L-1))).reshape(-1)
def ex(w,ops):
    M=w.reshape([2]*L)
    for j,p in ops:M=ap(M,p,j)
    return np.vdot(w,M.reshape(-1)).real
K={(a,b):0.5*(1j)**(a^b)*expm(-2j*h*a*Z)@Hd@expm(2j*h*b*Z) for a in (0,1) for b in (0,1)}
psi=np.zeros(D,complex)
for cfg in itertools.product((0,1),repeat=L):
    M=np.eye(2,dtype=complex)
    for m in range(L//2):M=M@K[(cfg[2*m],cfg[2*m+1])]
    psi[int(''.join(map(str,cfg)),2)]=np.trace(M)
nrm=np.linalg.norm(psi);psi/=nrm;w=U(U(psi));sg=(-1)**(L//2)
print('L=%d h=%.2f  norm before normalising %.4f ; ||U^2 psi - (%+d) psi|| = %.2e ; |<psi|U psi>| = %.4f ; |<psi|T psi>| = %.4f'%(L,h,nrm,sg,np.linalg.norm(w-sg*psi),abs(np.vdot(psi,U(psi))),abs(np.vdot(psi,T(psi)))))
# dimer scar multiplet
m=np.array([1,-1])/np.sqrt(2);Fd=expm(1j*h*Z);Dd=expm(1j*np.pi/4*np.kron(Z,Z))
for a in (Dd@np.kron(m,Fd@m),Dd@np.kron(Fd@m,m)):
    s=np.array([1.+0j])
    for _ in range(L//2):s=np.kron(s,a)
    if abs(abs(np.vdot(s,U(U(s))))-1)<1e-9:break
B=np.array([s,T(s),U(s),T(U(s))]).T;Q,_=np.linalg.qr(B)
print('   weight of MPS state in the dimer-scar multiplet: %.2e'%np.linalg.norm(Q.conj().T@psi)**2)
comps=[psi,T(psi),U(psi),T(U(psi))]
print('   orbit average: <X0X3> = %.5f (claimed -sin^4(2h)/4 = %.5f) ; <X0X1> = %.5f ; <Z0> = %.2e ; half-chain entropy of psi (bits) ='%(np.mean([ex(q,[(0,X),(3,X)]) for q in comps]),-np.sin(2*h)**4/4,np.mean([ex(q,[(0,X),(1,X)]) for q in comps]),np.mean([ex(q,[(0,Z)]) for q in comps])),end=' ')
sv=np.linalg.svd(psi.reshape(2**(L//2),-1),compute_uv=False);p=sv**2;p=p[p>1e-14];print('%.3f'%(-(p*np.log2(p)).sum()))
