import stim,numpy as np,random,itertools,time,collections
def build(L,m,layers):
  # layers: list of (tableau2, offset) ; gates on sites (c*m+offset, c*m+offset+1) for every cell c
  T=stim.Tableau(L)
  for t,off in layers:
    for c in range(L//m): T.append(t,[(c*m+off)%L,(c*m+off+1)%L])
  return T.inverse()   # Heisenberg map O -> U^dag O U
def shift(P,s,L):
  Q=stim.PauliString(L)
  for i in range(L):
    if P[i]: Q[(i+s)%L]=P[i]
  return Q
def candidates(m,kmax):
  for k in range(1,kmax+1):
    for s0 in range(m):
      for word in itertools.product('XYZ',repeat=k): yield s0,''.join(word)
def nilpotent_type(Ui,L,m,s0,word,p,N=40,shifts=8):
  O=stim.PauliString(L);base=L//2
  for i,c in enumerate(word): O[base+s0+i]=c
  Up=Ui
  for _ in range(p-1): Up=Up*Ui
  cur=O
  for n in range(1,N):
    cur=Up(cur)
    for sm in range(-shifts,shifts+1):
      if not O.commutes(shift(cur,sm*p*m,L)): return False
  return True
def ring_value(layers,m,q,s0,word,p,sh_cells):
  L=q*m;Ui=build(L,m,layers);Up=Ui
  for _ in range(p-1): Up=Up*Ui
  O=stim.PauliString(L)
  for i,c in enumerate(word):
    O[(s0+i)%L]=c;O[(s0+i+sh_cells*m)%L]=c
  gens=[O];cur=O;n=0
  while True:
    cur=Up(cur);n+=1
    if cur==O: break
    if cur==-O or n>5000: return None
    gens.append(cur)
  if not all(O.commutes(g) for g in gens): return None
  basis=[]
  for g in gens:
    v=np.concatenate(g.to_numpy()).astype(np.uint8);pp=g
    for col,bv,bp in basis:
      if v[col]: v^=bv;pp=pp*bp
    if not v.any():
      if pp.sign!=1: return None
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
def test_circuit(m,layers,kmax=4,Linf=None,budget=25):
  t0=time.time();Linf=Linf or 120*m;Ui=build(Linf,m,layers)
  for p in (1,2,4,8,16):
    for s0,word in candidates(m,kmax):
      if time.time()-t0>budget: return ('timeout',None)
      if nilpotent_type(Ui,Linf,m,s0,word,p):
        sh=((len(word)+m-1)//m+1)
        sh=p*((sh+p-1)//p)
        for q in (64,128):
          v=ring_value(layers,m,q,s0,word,p,sh)
          if v: return ('violation',dict(p=p,string=word,start=s0,ring_cells=q,value=v))
  return ('none found up to k=%d'%kmax,None)
if __name__=='__main__':
  random.seed(4)
  fams=[('qubit cell m=2, 2 layers',2,lambda:[(stim.Tableau.random(2),0),(stim.Tableau.random(2),1)]),
        ('qubit cell m=2, 4 layers',2,lambda:[(stim.Tableau.random(2),i%2) for i in range(4)]),
        ('qubit cell m=3, 3 layers',3,lambda:[(stim.Tableau.random(2),i) for i in range(3)]),
        ('qubit cell m=3, 6 layers',3,lambda:[(stim.Tableau.random(2),i%3) for i in range(6)])]
  T0=time.time()
  for name,m,gen in fams:
    res=collections.Counter();ex=None
    for trial in range(4):
      if time.time()-T0>100: break
      r,info=test_circuit(m,gen(),kmax=3 if m==3 else 4,budget=6)
      res[r]+=1
      if info and not ex: ex=info
    print(name,dict(res),'example:',ex,flush=True)
