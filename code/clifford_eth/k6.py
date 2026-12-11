exec(open('/tmp/cl/lazy2.py').read())
import pickle,glob
raw=pickle.load(open(glob.glob('/tmp/cl/cand_b_4_*.pkl')[0],'rb'))
lay=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
C=Circuit(2,lay);T0=time.time();ok=0;bad=[];n=0
for s0,w,v in strings_cells(2,6):
  if time.time()-T0>80: break
  n+=1
  if any_clique(Lazy(C,v),cmax=32): ok+=1
  else: bad.append((w,s0,v))
print(f'k=6: checked {n}/1458, quick clique {ok}, unresolved {len(bad)} [{time.time()-T0:.0f}s]',flush=True)
L=2*(2*800+20);Ui=build(L,2,lay)
for w,s0,v in bad[:8]:
  if time.time()-T0>110: break
  O=stim.PauliString(L)
  for i,c in enumerate(w): O[L//2+s0+i]=c
  cur=O;a=[0]
  for d in range(1,700): cur=Ui(cur);a.append(0 if O.commutes(cur) else 1)
  a=np.array(a);zp=[p for p in range(1,65) if not a[p::p].any()]
  print('  ',w,s0,'commuting U^p-orbit for p:',zp[:6],flush=True)
