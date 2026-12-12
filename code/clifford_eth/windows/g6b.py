exec(open('/tmp/cl/g6.py').read().split("which=sys.argv")[0])
import pickle,glob
raw=pickle.load(open(glob.glob('/tmp/cl/cand_b_4_*.pkl')[0],'rb'))
lay=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
C=Circuit(2,lay);T0=time.time()
for s0,w,v in strings_gap(2,6):
  if w in ('XIYYZY','YXIYYZ','XXZXIX') and s0==1:
    for cm in (400,1000):
      r=any_clique(Lazy(C,v),cmax=cm); print(w,cm,r,f'{time.time()-T0:.0f}s',flush=True)
      if r: break
