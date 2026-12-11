import sys,numpy as np
src=open('gD2.py').read(); exec(src.split("rng=np.random")[0])
h=float(sys.argv[1]); seed=int(sys.argv[2]); R=int(sys.argv[3])
rng=np.random.default_rng(seed); hits=[]
for r in range(R):
  res=minimize(cost,rng.normal(size=8*Dd*Dd),method='L-BFGS-B',options={'maxiter':400})
  if res.fun<1e-6: hits.append(res.x)
np.save(f'hits_{seed}.npy',np.array(hits)); print('seed',seed,'hits',len(hits),'of',R)
