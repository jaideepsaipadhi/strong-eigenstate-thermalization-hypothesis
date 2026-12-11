import sys, numpy as np
h=float(sys.argv[1]); D=int(sys.argv[2]); R=int(sys.argv[3]); m=int(sys.argv[4]) if len(sys.argv)>4 else 2
sys.argv=['x',str(h),'2',str(m),str(D),'0']; exec(open('probe.py').read().split('best=1')[0])
from scipy.optimize import minimize
rng=np.random.default_rng(int(1000*h)+D)
def classD(A):
  # dimer matrices N^{ab} = i^{-(a xor b)} A0^a A1^b ; test factorization N11 = N10 N00^-1 N01 and unitarity-propto of N00
  N={(a,b):(1j)**(-(a^b))*A[0][a]@A[1][b] for a in (0,1) for b in (0,1)}
  try: fac=np.linalg.norm(N[1,1]-N[1,0]@np.linalg.inv(N[0,0])@N[0,1])/np.linalg.norm(N[1,1])
  except: fac=np.nan
  sv=np.linalg.svd(N[0,0],compute_uv=False); return fac, sv.min()/sv.max()
for r in range(R):
  res=minimize(cost,rng.normal(size=4*p*D*D),method='BFGS',options={'maxiter':800})
  if res.fun<1e-6:
    A=unpack(res.x); E=sum(np.kron(a,a.conj()) for a in [A[0][s]@A[1][t] for s in (0,1) for t in (0,1)])
    e=np.sort(np.abs(np.linalg.eigvals(E)))[::-1]
    fac,cond=classD(A)
    print(f'h={h} D={D} U^{m}: infid {res.fun:.1e}  dimer-transfer |l2/l1| {e[1]/e[0]:.3f}  ClassD factorization err {fac:.1e}  N00 sv-ratio {cond:.3f}')
  else: print('no solution (best infid %.1e)'%res.fun)
