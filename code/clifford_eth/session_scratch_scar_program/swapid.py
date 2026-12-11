import numpy as np
exec(open('l5.py').read().split("def test")[0].replace("h=float(sys.argv[1])","h=1.1"),globals())
IO=ising([1,3,5,7,9,11]); IE=ising([0,2,4,6,8,10])
def ME(v):
  for k in range(L//2): v=apply2(v,W,2*k,2*k+1)
  return v
def Gd(v):
  v=v.reshape([2]*L)
  for j in range(L): v=np.moveaxis(np.tensordot(G.conj().T,v,axes=([1],[j])),0,j)
  return v.reshape(-1)
def Tsh(v): return np.moveaxis(v.reshape([2]*L),0,L-1).reshape(-1)
mvec=np.array([1,-1])/np.sqrt(2); Fd=np.diag([e(h),e(-h)])
Dg=np.diag(np.exp(-1j*np.pi/4*np.array([1,-1,-1,1]))); pair=Dg.conj().T@np.kron(mvec,Fd@mvec)
P=pair
for _ in range(L//2-1): P=np.kron(P,pair)
psiD=P/np.linalg.norm(P)
rng=np.random.default_rng(3); rnd=rng.normal(size=2**L)+1j*rng.normal(size=2**L); rnd/=np.linalg.norm(rnd)
for name,psi in (('Psi_dimer',psiD),('U Psi_dimer',Uf(psiD)),('T Psi_dimer',Tsh(psiD)),('Psi4',mps_dimer(K4)),('random',rnd)):
  lhs=IO*ME(IO*psi); rhs=Gd(psi)
  ov=np.vdot(rhs,lhs)
  print(f'{name:12s} |<G^dag psi | I_O M_E I_O psi>| = {abs(ov):.12f}')
