import numpy as np
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
L=8;h=1.1;D=2**L;idx=np.arange(D);bits=(idx[:,None]>>np.arange(L))&1;zs=1-2*bits
diag=np.exp(-1j*(np.pi/4*(zs*np.roll(zs,-1,1)).sum(1)+h*zs.sum(1)));ux=expm(-1j*np.pi/4*X)
def ap1(v,g):
    M=v.reshape([2]*L)
    for j in range(L):M=np.moveaxis(np.tensordot(g,np.moveaxis(M,L-1-j,0),axes=(1,0)),0,L-1-j)
    return M.reshape(-1)
U=lambda v:ap1(diag*v,ux)
rot=((idx<<1)|(idx>>(L-1)))&(D-1)
def T(v):
    w=np.empty_like(v);w[rot]=v;return w
rev=np.zeros(D,int)
for j in range(L):rev|=((idx>>j)&1)<<(L-1-j)
R=lambda v:v[rev]
Sg=lambda v:ap1(v,(Y+Z)/np.sqrt(2))
minus=np.array([1,-1])/np.sqrt(2);A=expm(1j*np.pi/4*np.kron(Z,Z))@np.kron(expm(1j*h*Z)@minus,minus)
psi=np.array([1.+0j])
for m in range(L//2):psi=np.kron(A,psi)
base=[psi,T(psi),U(psi),T(U(psi))]
def rank(vs):return np.linalg.matrix_rank(np.array(vs).T,1e-8)
print('rank base',rank(base))
for name,v in (('R psi',R(psi)),('Sigma psi',Sg(psi)),('R Sigma psi',R(Sg(psi)))):
    print(name,'in span of base:',rank(base+[v])==rank(base),' U^2-invariant:',abs(np.vdot(v,U(U(v)))).round(10))
allv=[]
for v in (psi,R(psi),Sg(psi),R(Sg(psi))):
    for w in (v,T(v),U(v),T(U(v))):allv.append(w)
print('rank of all images:',rank(allv))
# brute-force: other sign choices (s,t) in dimer (|s>, F^dag|t>) and F vs F^dag
for su in (1,-1):
  for sv in (1,-1):
    for fs in (1,-1):
      a=np.array([1,su])/np.sqrt(2);b=expm(1j*fs*h*Z)@(np.array([1,sv])/np.sqrt(2))
      A2=expm(1j*np.pi/4*np.kron(Z,Z))@np.kron(b,a);p=np.array([1.+0j])
      for m in range(L//2):p=np.kron(A2,p)
      print('u=|%+d>, v=F^(%+d dag)|%+d> : |<U^2>|=%.6f'%(su,fs,sv,abs(np.vdot(p,U(U(p))))))
print('--- overlaps')
for LL in (8,10,12):
    L=LL;D=2**L;idx=np.arange(D);bits=(idx[:,None]>>np.arange(L))&1;zs=1-2*bits
    diag=np.exp(-1j*(np.pi/4*(zs*np.roll(zs,-1,1)).sum(1)+h*zs.sum(1)));rot=((idx<<1)|(idx>>(L-1)))&(D-1)
    psi=np.array([1.+0j])
    for m in range(L//2):psi=np.kron(A,psi)
    b=[psi,T(psi),U(psi),T(U(psi))]
    G=np.abs(np.array([[np.vdot(x,y) for y in b] for x in b]))
    xx=lambda v,w:np.vdot(v,w[idx^3])
    X4=np.array([[xx(x,y) for y in b] for x in b])
    print('L',L,'|Gram| off-diag (T, U, TU):',np.round(G[0,1:],5),' 2^(1-L/2)=',2**(1-L/2),' |cos h|^(L)=%.5f'%abs(np.cos(h))**L,' <X0X1> diag:',np.round(np.diag(X4).real,4))
