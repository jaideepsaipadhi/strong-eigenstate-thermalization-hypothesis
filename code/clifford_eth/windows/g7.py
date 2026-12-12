exec(open('/tmp/cl/g6.py').read().split("which=sys.argv")[0])
import pickle,glob,sys,collections,time
raw=pickle.load(open(glob.glob('/tmp/cl/cand_b_4_*.pkl')[0],'rb'))
lay=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
C=Circuit(2,lay);T0=time.time()
s0want=int(sys.argv[1]);first=sys.argv[2]
res=collections.Counter();left=[]
for s0,w,v in strings_gap(2,7):
  if s0!=s0want or w[0]!=first: continue
  if any_clique(Lazy(C,v),cmax=32): res['clique']+=1
  elif any_clique(Lazy(C,v),cmax=160): res['ext']+=1
  else: res['none']+=1;left.append((w,s0))
print('chunk',s0want,first,dict(res),'unresolved',left,f'[{time.time()-T0:.0f}s]',flush=True)
