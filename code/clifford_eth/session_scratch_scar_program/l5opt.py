import sys
exec(open('l5.py').read().split("test(mps_dimer(K4)")[0].replace("L=12","L=8"))
from scipy.optimize import minimize
Dd=int(sys.argv[2])
def build(x):
  n=Dd*Dd; c=x[:4*n]+1j*x[4*n:]
  return {k:c[i*n:(i+1)*n].reshape(Dd,Dd) for i,k in enumerate([(0,0),(0,1),(1,0),(1,1)])}
def mps(Kt):
  psi=np.zeros(2**L,complex)
  for i in range(2**L):
    M=np.eye(Dd,dtype=complex)
    for d in range(L//2): M=M@Kt[(bits[2*d][i],bits[2*d+1][i])]
    psi[i]=np.trace(M)
  return psi/np.linalg.norm(psi)
def cost(x):
  psi=mps(build(x)); tot=0
  for parity in (0,1):
    Sb=[j for j in range(L) if j%2!=parity]; phi=ising(Sb)*psi
    for a in (parity+1,):
      region=list(range(a,a+4)); w=apply2(apply2(phi,W,a-1,a),W,(a+3)%L,(a+4)%L)
      tot+=np.sum((spec(phi,region)-spec(w,region))**2)
  return tot
rng=np.random.default_rng(5)
for r in range(int(sys.argv[3])):
  res=minimize(cost,rng.normal(size=8*Dd*Dd),method='L-BFGS-B',options={'maxiter':300})
  psi=mps(build(res.x)); ov=abs(np.vdot(psi,Uf(Uf(psi))))
  ent=spec(psi,[1,2,3,4])
  print(f'spec-cost {res.fun:.1e}  |<psi|U^2psi>| {ov:.4f}  half-chain top spec {np.round(ent[:3],3)}')
