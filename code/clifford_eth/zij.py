exec(open('/tmp/cl/gapchk.py').read().split("for name,lay,items")[0])
src=open('/tmp/cl/gen_qca.py').read();exec(src[src.index("def ring_value"):src.index("def test_circuit")])
def ring_value_word(layers,m,q,word,p,sh_cells,double=True):
  L=q*m;Ui=build(L,m,layers);Up=Ui
  for _ in range(p-1): Up=Up*Ui
  O=stim.PauliString(L)
  for i,c in enumerate(word):
    if c!='I': O[i%L]=c
    if double and c!='I': O[(i+sh_cells*m)%L]=c
  gens=[O];cur=O;n=0
  while True:
    cur=Up(cur);n+=1
    if cur==O: break
    if cur==-O or n>5000: return 'bad closure'
    gens.append(cur)
  if not all(O.commutes(g) for g in gens): return 'noncommuting'
  basis=[]
  for g in gens:
    v=np.concatenate(g.to_numpy()).astype(np.uint8);pp=g
    for col,bv,bp in basis:
      if v[col]: v^=bv;pp=pp*bp
    if not v.any():
      if pp.sign!=1: return '-I'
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
  val=1;c=O
  for j in range(1,p): c=Ui(c);val+=member(c)
  return val/p
for q in (8,16,32,64):
  print('VaVb Z0 I1 Y2, ring',2*q,'sites, p=2:  single:',ring_value_word(lv,2,q,'ZIY',2,0,double=False),' doubled:',ring_value_word(lv,2,q,'ZIY',2,4))
