import sys
exec(open('dw2.py').read().split('for w in')[0].replace('h=1.1; L=9','h=float(sys.argv[1]); L=int(sys.argv[2])'))
w=int(sys.argv[3])
S=np.array([b for s in range(L) for b in window_basis(s,w)]).T
Q,R=np.linalg.qr(S); r=np.sum(np.abs(np.diag(R))>1e-9); Q=Q[:,:r]
M=Q.conj().T@np.array([U(U(Q[:,i])) for i in range(r)]).T
ev,V=np.linalg.eig(M); good=np.where(np.abs(np.abs(ev)-1)<1e-8)[0]
print('L',L,'h',h,'dim',r,'unimodular eigs',len(good))
for g in good[:4]:
  psi=Q@V[:,g]; psi/=np.linalg.norm(psi)
  res=np.linalg.norm(U(U(psi))-ev[g]*psi)
  # local obs: <X_j X_{j+1}> profile
  def ev2(j):
    v=psi.reshape([2]*L); v=np.moveaxis(np.tensordot(X,v,axes=([1],[j])),0,j); v=np.moveaxis(np.tensordot(X,v,axes=([1],[(j+1)%L])),0,(j+1)%L)
    return np.vdot(psi,v.reshape(-1)).real
  Zj=[np.vdot(psi,sg[j]*psi).real for j in range(L)]
  print(' res',f'{res:.1e}','XX',np.round([ev2(j) for j in range(L)],3),'Z',np.round(Zj,3))
