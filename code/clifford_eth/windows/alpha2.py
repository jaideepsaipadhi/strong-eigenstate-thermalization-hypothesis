import os,numpy as np,pickle,stim
exec(open('/tmp/cl/alpha.py').read().split("for spec in")[0].replace("return int(round(-r.fun)) if r.x is not None else None, r.status","return [i for i in range(T) if r.x[i]>0.5]"))
exec(open('/tmp/cl/zij.py').read().split("def ring_value_word")[0])
raw=pickle.load(open('/tmp/cl/circuits/%s.pkl'%os.environ['CIRC'],'rb'))
layR=[(stim.Tableau.from_conjugated_generators(xs=[stim.PauliString(x) for x in xs],zs=[stim.PauliString(z) for z in zs]),o) for xs,zs,o in raw]
def th3(word,s0,q,S):
  L=2*q;Ui=build(L,2,layR);O=stim.PauliString(L)
  for i,c in enumerate('I'*s0+word):
    if c!='I': O[i%L]=c
  orb=[O];c=Ui(O)
  while c!=O and c!=-O and len(orb)<20000: orb.append(c);c=Ui(c)
  T=len(orb);gens=[orb[t] for t in S if t<T]
  assert all(a.commutes(b) for a in gens for b in gens)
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
  return T,round(sum(member(o) for o in orb)/T,4)
for spec in os.environ['STRS'].split(','):
  w,s0=spec.split(':');s0=int(s0)
  for q in (16,32,64):
    T,Dd=ringD(w,s0,q);S=alpha(T,Dd)
    print(w,s0,q,'|S|/T',round(len(S)/T,3),'Theorem3 value',th3(w,s0,q,S),flush=True)
