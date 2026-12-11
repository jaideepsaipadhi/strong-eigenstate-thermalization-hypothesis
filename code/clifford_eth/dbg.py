exec(open('/tmp/cl/lazy.py').read())
raw=pickle.load(open('/tmp/cl/best_2_6.pkl','rb'))
lay=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
C=Circuit(2,lay);v=[[1,0,0,0]];Lz=Lazy(C,v)
t0=time.time()
for rr in (1,2,3):
  Zs=cycle_states(Lz,Lz.start,[0]*rr,cap=200000);print('zeros^',rr,'cycle states:',None if Zs is None else len(Zs),f'{time.time()-t0:.1f}s',flush=True)
st=Lz.start;cyc=cycle_states(Lz,st,[1],cap=200000);print('ones cycle states:',None if cyc is None else len(cyc),f'{time.time()-t0:.1f}s')
print('memo size',len(Lz.memo))
