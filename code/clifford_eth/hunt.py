exec(open('/tmp/cl/search_cert.py').read().split("random.seed(int(sys.argv[1]))")[0])
import pickle
T0=time.time();tries=0
while time.time()-T0<100:
  lay=[(stim.Tableau.random(2),i%2) for i in range(4)];tries+=1
  M=Mmat_gen(2,lay)
  if max(abs(o) for r in M for c in r for o in c)>2: continue
  if kstar(2,lay,5)<6: continue
  rng,why=certify_range(lay,5,100,T0)
  print(f'[{time.time()-T0:.0f}s, {tries} tries] scanner k*>5 circuit: certified range {rng} ({why})',flush=True)
  if rng>=4:
    pickle.dump([([str(t.x_output(k)) for k in range(2)],[str(t.z_output(k)) for k in range(2)],o) for t,o in lay],open(f'/tmp/cl/cand_{sys.argv[1]}_{rng}_{tries}.pkl','wb'))
