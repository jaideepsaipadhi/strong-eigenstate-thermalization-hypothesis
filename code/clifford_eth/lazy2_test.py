exec(open('/tmp/cl/lazy2.py').read())
raw=pickle.load(open('/tmp/cl/best_2_6.pkl','rb'))
lay=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
C=Circuit(2,lay);t0=time.time()
for s0,w,v in strings_cells(2,1):
  print(w,s0,any_clique(Lazy(C,v)),f'[{time.time()-t0:.0f}s]',flush=True)
