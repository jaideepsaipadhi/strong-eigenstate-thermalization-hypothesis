import numpy as np, itertools
h=1.1; L=8
X=np.array([[0,1],[1,0]],complex); Z=np.diag([1.,-1]).astype(complex); I2=np.eye(2)
k=(I2-1j*X)/np.sqrt(2); F=np.diag([np.exp(-1j*h),np.exp(1j*h)])
Dg=np.diag(np.exp(-1j*np.pi/4*np.array([1,-1,-1,1])))
minus=np.array([1,-1])/np.sqrt(2)
pair=Dg.conj().T@np.kron(minus,F.conj().T@minus)   # D^dag(|-> ⊗ F^dag|->)
def place(vecs_sites):
  # vecs_sites: list of (sites tuple, vector)
  psi=np.ones(1,complex); order=[]
  for s,v in vecs_sites: psi=np.kron(psi,v); order+=list(s)
  psi=psi.reshape([2]*L); return np.transpose(psi,np.argsort(order)).reshape(-1)
idx=np.arange(2**L); sg=1-2*np.array([(idx>>(L-1-j))&1 for j in range(L)])
zz=np.exp(-1j*np.pi/4*sum(sg[j]*sg[(j+1)%L] for j in range(L)))
G=k@F
def U(v):
  v=(zz*v).reshape([2]*L)
  for j in range(L): v=np.moveaxis(np.tensordot(G,v,axes=([1],[j])),0,j)
  return v.reshape(-1)
def defect_basis(s):  # pairs start at s+1: (s+1,s+2),...; free site s ; two basis states for free spin
  B=[]
  for f in (np.array([1,0]),np.array([0,1])):
    lst=[((s,),f.astype(complex))]+[(((s+1+2*m)%L,(s+2+2*m)%L),pair) for m in range((L-1)//2)]
    B.append(place(lst))
  return B
psi=place([((2*m,2*m+1),pair) for m in range(4)])
w=U(U(psi)); print('even ring dimer |<psi|U^2psi>|',abs(np.vdot(psi,w)))
