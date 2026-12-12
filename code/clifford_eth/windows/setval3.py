exec(open('/tmp/cl/zij.py').read().split("for q in (8,16,32,64):")[0])
import pickle
raw=pickle.load(open('/tmp/cl/circuits/four_layer_window5_circuit.pkl','rb'))
lay4=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
def value(word,q,margin):
  L=q*2;Ui=build(L,2,lay4);O=stim.PauliString(L)
  for i,c in enumerate(word):
    if c!='I': O[i%L]=c
  orb=[O];c=Ui(O)
  while c!=O and len(orb)<20000: orb.append(c);c=Ui(c)
  T=len(orb)
  S=[t for t in range(0,T,4) if (t%(2*q))<=q-margin]
  gens=[orb[t] for t in S]
  if not all(a.commutes(b) for a in gens for b in gens): return T,'noncommuting'
  basis=[]
  for g in gens:
    v=np.concatenate(g.to_numpy()).astype(np.uint8);pp=g
    for col,bv,bp in basis:
      if v[col]: v^=bv;pp=pp*bp
    if not v.any():
      if pp.sign!=1: return T,'-I'
      continue
    col=int(np.argmax(v));nb=[]
    for c2,bv2,bp2 in basis:
      if bv2[col]: bv2=bv2^v;bp2=bp2*pp
      nb.append((c2,bv2,bp2))
    basis=nb+[(col,v,pp)]
  def member(qq):
    v=np.concatenate(qq.to_numpy()).astype(np.uint8);pp=qq
    for col,bv,bp in basis:
      if v[col]: v^=bv;pp=pp*bp
    return 0 if v.any() else int(pp.sign.real)
  return T,round(sum(member(o) for o in orb)/T,4),len(S)
for w in ('IZIXIZIYXX','IZIZZYZZYX','IXXZXIX'):
  print(w,[(2*q,value(w,q,8)) for q in (16,32,64,128)],flush=True)
