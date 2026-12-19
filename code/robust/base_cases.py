# Base cases of the renormalization: beta = 0, gamma supported on {-1,0,1}, gamma != 0.
import exact_general as E
orig=E.polys
dirs=[(1,-1),(2,-1),(2,1),(1,1),(2,2),(2,-2),(4,-4),(4,4),(8,-4),(8,4),(4,-2),(4,2),(1,0),(2,0),(4,0)]
for cm1 in (0,1):
  for c0 in (0,1):
    for c1 in (0,1):
      gam={e for e,c in ((-1,cm1),(0,c0),(1,c1)) if c}
      if not gam: continue
      E.polys=lambda s,g=gam:(sorted(g),[])
      found=[(q,r) for q,r in dirs if E.prove(None,q,r)[0]]
      print("gamma =",sorted(gam)," Riesz directions proved:",found[:4],flush=True)
