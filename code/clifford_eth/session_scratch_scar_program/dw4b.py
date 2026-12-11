import sys
exec(open('dw3b.py').read().split("ev,V=")[0])
for n in (1,2,3):
  M=Q.conj().T@np.array([ (lambda v: [v:=U(v) for _ in range(2*n)][-1])(Q[:,i]) for i in range(r)]).T
  print('U^%d top weights'%(2*n),np.round(np.linalg.svd(M,compute_uv=False)[:4]**2,6))
for n in (1,):  # what about odd powers U^1, U^3
  pass
M1=Q.conj().T@np.array([U(Q[:,i]) for i in range(r)]).T
print('U^1 top',np.round(np.linalg.svd(M1,compute_uv=False)[:4]**2,6))
