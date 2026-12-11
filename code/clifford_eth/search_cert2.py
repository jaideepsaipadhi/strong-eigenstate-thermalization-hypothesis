exec(open('/tmp/cl/lazy2.py').read())
exec(open('/tmp/cl/climb.py').read().split("import sys\nm=int")[0].split("exec(open('/tmp/cl/genC.py')")[1].join(["exec(open('/tmp/cl/genC.py').read().split(\"random.seed(4);T0\")[0])",""]) if False else "")
src=open('/tmp/cl/climb.py').read();exec(src[:src.index("import sys\nm=int")])
import sys,random
def certify_range(lay,kmax,budget,t0):
  C=Circuit(2,lay)
  if C.r>2: return 0,'radius>2'
  for k in range(1,kmax+1):
    for s0,w,v in strings_cells(2,k):
      if time.time()-t0>budget: return k-1,'timeout'
      Lz=Lazy(C,v)
      if not any_clique(Lz,cmax=32): return k-1,f'no clique for {w}@{s0}'
  return kmax,'all certified'
random.seed(int(sys.argv[1]));T0=time.time();found=[]
while time.time()-T0<95:
  depth=random.choice([2,4]);lay=[(stim.Tableau.random(2),i%2) for i in range(depth)]
  M=Mmat_gen(2,lay)
  if max(abs(o) for r in M for c in r for o in c)>2: continue
  ks=kstar(2,lay,5)
  if ks<5: continue
  t1=time.time();rng,why=certify_range(lay,4,95,T0)
  found.append((depth,ks,rng,why,round(time.time()-t1)))
  if rng==4 and ks>=6:
    import pickle;pickle.dump([([str(t.x_output(k)) for k in range(2)],[str(t.z_output(k)) for k in range(2)],o) for t,o in lay],open(f'/tmp/cl/cand_{sys.argv[1]}_{len(found)}.pkl','wb'))
  print('candidate depth',depth,'scanner k*>=',ks,'-> certified strong-ETH range',rng,'(',why,')',flush=True)
print('done',len(found))
