exec(open('/tmp/cl/certr.py').read())
raw=pickle.load(open('/tmp/cl/best_2_6.pkl','rb'))
lay=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
C=Circuit(2,lay);print('best depth-6 circuit: radius',C.r,' Q terms',sum(bin(x).count('1') for x in C.Q.values()),flush=True)
t0=time.time();summ={};first=None
for k in range(1,8):
  ob=0;cl=0;neither=0;ps=[]
  for s0,word,v in strings_cells(2,k):
    if time.time()-t0>105: break
    T,O=C.automaton(v);o=obstruction(T,O)
    if o: ob+=1;ps.append(o);first=first or (word,s0,o)
    elif clique(T,O): cl+=1
    else: neither+=1
  summ[k]=(cl,ob,neither,sorted(set(ps)))
  print(f'k={k}: clique {cl}, certified obstruction {ob} (periods {sorted(set(ps))}), neither {neither}  [{time.time()-t0:.0f}s]',flush=True)
  if time.time()-t0>105 or ob: break
print('first obstruction:',first)
