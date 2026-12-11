import numpy as np
from scipy.linalg import schur
H=np.array([[1,1],[1,-1]])/np.sqrt(2);S=np.diag([1,1j]);SW=np.eye(4)[[0,2,1,3]];CZ=np.diag([1,1,1,-1])
V0=np.kron(H@S,H@S)@SW@CZ
iSW=SW@np.diag([1,1j,1j,1]);Va=np.kron(np.eye(2),S@H)@iSW;Vb=np.kron(S@H,S@H)@iSW
X=np.array([[0,1],[1,0]]);Z=np.diag([1.,-1]);Y=np.array([[0,-1j],[1j,0]])
def apply2(psi,V,j,k,L):
  p=psi.reshape([2]*L);p=np.moveaxis(p,[j,k],[0,1]).reshape(4,-1);p=(V@p).reshape([2,2]+[2]*(L-2))
  return np.moveaxis(p,[0,1],[j,k]).reshape(-1)
def U(psi,L):
  for j in range(0,L,2): psi=apply2(psi,Va,j,j+1,L)
  for j in range(1,L,2): psi=apply2(psi,Vb,j,(j+1)%L,L)
  return psi
def op(ops,L):
  M=np.array([[1.]])
  for k in range(L): M=np.kron(M,ops.get(k,np.eye(2)))
  return M
for L in (10,12):
  N=2**L;Um=np.empty((N,N),complex)
  E=np.eye(N)
  for i in range(N): Um[:,i]=U(E[:,i],L)
  T,Q=schur(Um,output='complex')
  ev=np.diag(T)
  # group degenerate eigenvalues
  ang=np.angle(ev);order=np.argsort(ang);
  groups=[];cur=[order[0]]
  for a,b in zip(order[:-1],order[1:]):
    if abs(np.exp(1j*ang[b])-np.exp(1j*ang[a]))<1e-8: cur.append(b)
    else: groups.append(cur);cur=[b]
  groups.append(cur)
  res={}
  for nm,o in [('X1X2X3X4X5',{1:X,2:X,3:X,4:X,5:X}),('Y1Y2Z3Y4Z5',{1:Y,2:Y,3:Z,4:Y,5:Z}),('X0Y1Y2X3Z4',{0:X,1:Y,2:Y,3:X,4:Z}),('control X0X1X2X3X4',{0:X,1:X,2:X,3:X,4:X})]:
    O=op(o,L);mx=0
    for g in groups:
      B=Q[:,g];M=B.conj().T@O@B;mx=max(mx,np.max(np.abs(np.linalg.eigvalsh((M+M.conj().T)/2))))
    res[nm]=round(mx,4)
  print('L',L,'maxdeg',max(len(g) for g in groups),res)
