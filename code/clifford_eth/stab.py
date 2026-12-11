import stim,numpy as np,sys,time
H=np.array([[1,1],[1,-1]])/np.sqrt(2);S=np.diag([1,1j]);SW=np.eye(4)[[0,2,1,3]];I2=np.eye(2)
iSW=SW@np.diag([1,1j,1j,1]);Va=np.kron(I2,S@H)@iSW;Vb=np.kron(S@H,S@H)@iSW
tVa=stim.Tableau.from_unitary_matrix(Va,endian='big');tVb=stim.Tableau.from_unitary_matrix(Vb,endian='big')
def floquet(L):
  T=stim.Tableau(L)
  for j in range(0,L,2): T.append(tVa,[j,j+1])
  for j in range(1,L,2): T.append(tVb,[j,(j+1)%L])
  return T
def reduce(p,basis):
  # basis: list of (pivot_index, pivot_type, PauliString); returns reduced
  for piv,(q,kind),b in basis:
    xs,zs=p.to_numpy()
    if (xs[q],zs[q])==kind or (kind==(1,1) and xs[q] and zs[q]) :
      pass
  return p
def run(L,ops,maxn=4000):
  U=floquet(L);Ui=U.inverse()
  O=stim.PauliString(L)
  for s,c in ops.items(): O[s]=c
  U4i=Ui*Ui*Ui*Ui  # composition: check order irrelevant since same tableau
  gens=[O];cur=O;n=0
  while True:
    cur=U4i(cur);n+=1
    if cur==O or cur==-O or n>=maxn: break
    gens.append(cur)
  closed_sign = '+' if cur==O else ('-' if cur==-O else 'open')
  # commutation
  allc=all(gens[0].commutes(g) for g in gens)  # by U^4 invariance pairwise <-> with first, if orbit closed
  # F2 elimination with sign tracking
  m=len(gens);X=np.array([np.concatenate(g.to_numpy()) for g in gens],dtype=np.uint8)
  basis=[];vecs=[];paulis=[];minusI=False
  piv=[]
  for i in range(m):
    v=X[i].copy();p=gens[i]
    for (col,bv,bp) in basis:
      if v[col]: v^=bv;p=p*bp
    if not v.any():
      if p.sign==-1: minusI=True
      continue
    col=int(np.argmax(v));
    # keep reduced-echelon: eliminate col from existing
    newb=[]
    for (c2,bv2,bp2) in basis:
      if bv2[col]: bv2=bv2^v;bp2=bp2*p
      newb.append((c2,bv2,bp2))
    basis=newb+[(col,v,p)]
  def member(q):
    v=np.concatenate(q.to_numpy()).astype(np.uint8);p=q
    for (col,bv,bp) in basis:
      if v[col]: v^=bv;p=p*bp
    if v.any(): return 0
    return int(p.sign.real)  # p = ±I ; q in G with sign
  extras=[]
  cur=O
  for j in range(1,4):
    cur=Ui(cur);extras.append(member(cur))   # O(j); need O(-j) equiv by U^4 inv: use O(4-j)
  lb=(1+sum(extras))/4
  return dict(L=L,orbit=len(gens),closed=closed_sign,allcommute=allc,rank=len(basis),minusI=minusI,members=extras,lower_bound=lb)
for ops in [{1:'X',2:'X',3:'X',4:'X',5:'X'},{1:'Y',2:'Y',3:'Z',4:'Y',5:'Z'},{0:'X',1:'Y',2:'Y',3:'X',4:'Z'}]:
  for L in (16,24,32,48,64):
    t0=time.time();r=run(L,ops);print(''.join(f'{c}{s}' for s,c in ops.items()),r,f'[{time.time()-t0:.1f}s]',flush=True)
