exec(open('/tmp/cl/certr.py').read())
raw=pickle.load(open('/tmp/cl/best_2_6.pkl','rb'))
lay=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
C=Circuit(2,lay)
print('Q =',{b:bin(x) for b,x in sorted(C.Q.items())})
for s0,word,v in list(strings_cells(2,1))[:3]:
  t0=time.time();T,O=C.automaton(v);print(word,s0,'minimal states',len(O),f'{time.time()-t0:.1f}s',flush=True)
