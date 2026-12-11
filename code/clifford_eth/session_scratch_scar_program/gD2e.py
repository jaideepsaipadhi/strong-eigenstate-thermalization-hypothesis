import numpy as np, sys
x=np.load('hit2.npy')
for LL in (8,10,12,14):
  exec(open('l5.py').read().split("def test")[0].replace("L=12","L=%d"%LL).replace("h=float(sys.argv[1])","h=1.1"),globals())
  n=4; c=x[:16]+1j*x[16:]; Kt={k:c[i*n:(i+1)*n].reshape(2,2) for i,k in enumerate([(0,0),(0,1),(1,0),(1,1)])}
  psi=np.zeros(2**L,complex)
  for i in range(2**L):
    M=np.eye(2,dtype=complex)
    for d in range(L//2): M=M@Kt[(bits[2*d][i],bits[2*d+1][i])]
    psi[i]=np.trace(M)
  psi/=np.linalg.norm(psi); ov=abs(np.vdot(psi,Uf(Uf(psi))))
  zs=[np.vdot(psi,sg[j]*psi).real for j in range(2)]
  print('L',LL,'1-|<psi|U^2psi>| = %.2e'%(1-ov),' <Z0>,<Z1>',np.round(zs,4))
