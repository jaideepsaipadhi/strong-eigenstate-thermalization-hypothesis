import numpy as np
x=np.load('/tmp/q/cens_2_1_9.npy'); D=2; n=4; c=x[:4*n]+1j*x[4*n:]; N=c.reshape(2,2,D,D)
T=np.einsum('stij,stkl->ikjl',N.conj(),N).reshape(4,4); ev=np.sort(np.abs(np.linalg.eigvals(T)))[::-1]; print('transfer ratios',np.round(ev/ev[0],4))
for LL in (8,10,14):
  exec(open('/tmp/q/l5.py').read().split("def test")[0].replace("L=12","L=%d"%LL).replace("h=float(sys.argv[1])","h=1.1"),globals())
  psi=np.zeros(2**L,complex)
  for i in range(2**L):
    M=np.eye(D,dtype=complex)
    for d in range(L//2): M=M@N[bits[2*d][i],bits[2*d+1][i]]
    psi[i]=np.trace(M)
  psi/=np.linalg.norm(psi)
  def ev2(ops):
    v=psi.reshape([2]*L)
    for j,o in ops: v=np.moveaxis(np.tensordot(o,v,axes=([1],[j])),0,j)
    return np.vdot(psi,v.reshape(-1)).real
  Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1]).astype(complex)
  print('L',LL,'1-|<psi|U^2psi>| %.1e'%(1-abs(np.vdot(psi,Uf(Uf(psi))))),' <X0X1> %.4f <X1X2> %.4f <Z0> %.4f <Y0Z1> %.4f'%(ev2([(0,X),(1,X)]),ev2([(1,X),(2,X)]),ev2([(0,Z)]),ev2([(0,Y),(1,Z)])))
