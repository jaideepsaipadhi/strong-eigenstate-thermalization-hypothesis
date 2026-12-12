exec(open('/tmp/cl/zij.py').read().split("for q in (8,16,32,64):")[0])
def set_value(layers,q,word):
  L=q*2;Ui=build(L,2,layers);O=stim.PauliString(L)
  for i,c in enumerate(word):
    if c!='I': O[i%L]=c
  orb=[O];c=Ui(O)
  while c!=O and len(orb)<5000: orb.append(c);c=Ui(c)
  T=len(orb)
  S=[t for t in range(0,T,4) if ((t%(T//2))<T//4)]
  gens=[orb[t] for t in S]
  assert all(a.commutes(b) for a in gens for b in gens)
  basis=[]
  for g in gens:
    v=np.concatenate(g.to_numpy()).astype(np.uint8);pp=g
    for col,bv,bp in basis:
      if v[col]: v^=bv;pp=pp*bp
    if not v.any():
      if pp.sign!=1: return T,'-I in G'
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
  return T,sum(member(o) for o in orb)/T,len(S)
for w0 in ('XIIIZIZ','IXIIXIIZ','IZYYIIZZ'):
 for q in (16,32,64):
  print(w0,2*q,set_value(ln,q,w0),flush=True)
