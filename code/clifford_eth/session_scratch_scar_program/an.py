import numpy as np, sys
sys.argv=['x','1.1','1','1','4','0']; exec(open('probe.py').read().split('best=1')[0])
x=np.load('xD4.npy'); A=unpack(x)[0]
ev=np.sort(np.abs(np.linalg.eigvals(tm([A],[A]))))[::-1]; print('E spectrum ratio',ev[:5]/ev[0])
L=int(sys.argv[-1]) if False else None
for L in (7,9,11):
  psi=np.zeros(2**L,complex)
  for idx in range(2**L):
    M=np.eye(D,dtype=complex)
    for j in range(L): M=M@A[(idx>>(L-1-j))&1]
    psi[idx]=np.trace(M)
  psi/=np.linalg.norm(psi)
  idx=np.arange(2**L); sg=1-2*np.array([(idx>>(L-1-j))&1 for j in range(L)])
  v=np.exp(-1j*np.pi/4*sum(sg[j]*sg[(j+1)%L] for j in range(L)))*psi
  v=v.reshape([2]*L)
  for j in range(L): v=np.moveaxis(np.tensordot(G,v,axes=([1],[j])),0,j)
  v=v.reshape(-1)
  zm=np.vdot(psi,(sg[0]*psi)).real
  print(L,'|<psi|U psi>|',abs(np.vdot(psi,v)),' <Z0>',zm)
