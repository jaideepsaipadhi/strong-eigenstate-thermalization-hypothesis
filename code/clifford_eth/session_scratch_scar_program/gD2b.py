import sys,numpy as np
src=open('gD2.py').read()
exec(src.split("rng=np.random")[0])
rng=np.random.default_rng(int(sys.argv[2])); hits=[]
for r in range(int(sys.argv[3])):
  res=minimize(cost,rng.normal(size=8*Dd*Dd),method='L-BFGS-B',options={'maxiter':500})
  if res.fun<1e-6: hits.append(res.x)
print('hits',len(hits))
for x in hits:
  for LL in (10,12):
    exec(open('l5.py').read().split("def mps_dimer")[0].replace("L=12","L=%d"%LL).replace("h=float(sys.argv[1])","h=%s"%sys.argv[1]),globals())
    Kt=build(x)
    psi=np.zeros(2**L,complex)
    for i in range(2**L):
      M=np.eye(2,dtype=complex)
      for d in range(L//2): M=M@Kt[(bits[2*d][i],bits[2*d+1][i])]
      psi[i]=np.trace(M)
    psi/=np.linalg.norm(psi); print(' L',LL,'|<psi|U^2 psi>|',round(abs(np.vdot(psi,Uf(Uf(psi)))),6))
