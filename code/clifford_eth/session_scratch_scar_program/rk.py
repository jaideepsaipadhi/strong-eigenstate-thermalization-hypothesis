import numpy as np
exec(open('l5.py').read().split("def test")[0].replace("h=float(sys.argv[1])","h=1.1"),globals())
psi=mps_dimer(K4)
def rank(v,region):
  v=np.moveaxis(v.reshape([2]*L),region,list(range(len(region)))).reshape(2**len(region),-1)
  s=np.linalg.svd(v,compute_uv=False); return int(np.sum(s>1e-9*s[0]))
IE=ising([0,2,4,6,8,10])   # in-pair bonds (2k,2k+1)
for name,v in (('psi',psi),('I_E psi',IE*psi),('I_E^-1 psi',IE.conj()*psi)):
  print(name,' region [1..6] (cuts inside pairs):',rank(v,list(range(1,7))),'  region [0..5] (cuts between pairs):',rank(v,list(range(0,6))))
