import sys
exec(open('l5opt.py').read().split("def cost")[0].replace("sys.argv[2]","'2'"))
from scipy.optimize import minimize
h=float(sys.argv[1])
def cost(x):
  psi=mps(build(x)); return 1-abs(np.vdot(psi,Uf(Uf(psi))))**(2/L)
rng=np.random.default_rng(int(sys.argv[2]))
for r in range(int(sys.argv[3])):
  res=minimize(cost,rng.normal(size=8*Dd*Dd),method='L-BFGS-B',options={'maxiter':500})
  if res.fun>1e-6: print('no (%.1e)'%res.fun); continue
  N=build(res.x); Nt={(a,b):(1j)**(-(a^b))*N[(a,b)] for a in (0,1) for b in (0,1)}
  E=sum(np.kron(N[k],N[k].conj()) for k in N); ev=np.sort(np.abs(np.linalg.eigvals(E)))[::-1]
  try: fac=np.linalg.norm(Nt[1,1]-Nt[1,0]@np.linalg.inv(Nt[0,0])@Nt[0,1])/np.linalg.norm(Nt[1,1])
  except Exception: fac=np.nan
  print(f'found infid {res.fun:.1e} | dimer transfer |l_k/l_1| {np.round(ev[1:4]/ev[0],3)} | ClassD factorization err {fac:.1e} | cond(N00t) {np.linalg.cond(Nt[0,0]):.1f}')
