import numpy as np,stim,itertools,time,sys
H=np.array([[1,1],[1,-1]])/np.sqrt(2);S=np.diag([1,1j]);SW=np.eye(4)[[0,2,1,3]];I2=np.eye(2);iSW=SW@np.diag([1,1j,1j,1])
Va=np.kron(I2,S@H)@iSW;Vb=np.kron(S@H,S@H)@iSW
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
P1={'I':I2,'X':X,'Y':Y,'Z':Z}
def apply2(psi,V,j,k,L):
  p=psi.reshape([2]*L);p=np.moveaxis(p,[j,k],[0,1]).reshape(4,-1);p=(V@p).reshape([2,2]+[2]*(L-2))
  return np.moveaxis(p,[0,1],[j,k]).reshape(-1)
def Umat(L,layers):
  N=2**L;U=np.eye(N,dtype=complex)
  for V,off in layers:
    for j in range(off,L,2): U=np.apply_along_axis(lambda c:apply2(c,V,j,(j+1)%L,L),0,U)
  return U
def opmat(word,L):
  M=np.array([[1]],complex)
  for k in range(L): M=np.kron(M,P1[word[k]] if k<len(word) else I2)
  return M
for L in (8,10,12):
  t0=time.time();U=Umat(L,[(Va,0),(Vb,1)])
  w,V=np.linalg.eig(U);ang=np.angle(w)
  # cluster eigenvalues
  order=np.argsort(ang);groups=[];cur=[order[0]]
  for a,b in zip(order[:-1],order[1:]):
    if abs(np.exp(1j*ang[b])-np.exp(1j*ang[a]))<1e-6: cur.append(b)
    else: groups.append(cur);cur=[b]
  groups.append(cur)
  # orthonormal basis per eigenspace
  Qs=[np.linalg.qr(V[:,g])[0] for g in groups]
  dims=[len(g) for g in groups]
  worst=0;arg=None
  words=[''.join(p) for k in range(1,5) for p in itertools.product('IXYZ',repeat=k) if p[0]!='I' and p[-1]!='I']
  for wd in words:
    O=opmat(wd,L)
    for Q,d in zip(Qs,dims):
      val=abs(np.trace(Q.conj().T@O@Q))/d
      if val>worst: worst,arg=val,(wd,d)
  print(f'L={L}: #eigenspaces {len(groups)}, dims min/max {min(dims)}/{max(dims)}; max over windows<=4 of |tr(P_E O)|/d_E = {worst:.4f} at {arg}  [{time.time()-t0:.0f}s]',flush=True)
