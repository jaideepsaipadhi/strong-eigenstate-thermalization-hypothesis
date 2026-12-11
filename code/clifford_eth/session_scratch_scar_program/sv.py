import numpy as np
h=1.1
I2=np.eye(2);X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
s1=(Y+Z)/np.sqrt(2); K=(I2-1j*X)/np.sqrt(2); F=np.diag([np.exp(-1j*h),np.exp(1j*h)])
def kronall(m,L):
  M=np.array([[1]],complex)
  for _ in range(L): M=np.kron(M,m)
  return M
for L in (4,5,6,7,8,9):
  idx=np.arange(2**L); sg=1-2*np.array([(idx>>(L-1-j))&1 for j in range(L)])
  d=np.exp(-1j*(np.pi/4*sum(sg[j]*sg[(j+1)%L] for j in range(L))+h*sg.sum(0)))
  U=kronall(K,L)@np.diag(d)            # U = k^L F^L D  (F diag included in d)
  Sig=kronall(s1,L); V=kronall(Y,L)@np.diag(d)
  r=np.vdot((Sig@V).reshape(-1),U.reshape(-1))/np.vdot(U.reshape(-1),U.reshape(-1))
  ok=np.allclose(Sig@V, r*U)
  V2=V@V; c2=V2[0,0]
  comm=np.linalg.norm(Sig@V-V@Sig); acomm=np.linalg.norm(Sig@V+V@Sig)
  ev=np.linalg.eigvals(U@U); dimP=np.sum(np.abs(ev-c2)<1e-8)
  T=np.roll(np.eye(2**L).reshape([2]*L+[2]*L),1,axis=0).reshape(2**L,2**L) if False else None
  print(f'L={L}: Sig V = {np.round(r,4)}*U: {ok} | V^2 = {np.round(c2,4)}*1: {np.allclose(V2,c2*np.eye(2**L))} | ||[Sig,V]|| {comm:.2f} ||{{Sig,V}}|| {acomm:.2f} | dim ker(U^2 - V^2/(r^2)?)',
        np.sum(np.abs(ev-c2/r**2)<1e-8), ' tr Sig',np.round(np.trace(Sig).real,3),' tr V',np.round(abs(np.trace(V)),3))
