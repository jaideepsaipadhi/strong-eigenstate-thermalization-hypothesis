exec(open('/tmp/cl/lemB.py').read().split("# 1) Lemma A")[0])
def core_and_r(Dc,A=12,B=4,Nt=220):
  D2=frozenset((e,j) for j,c in enumerate(Dc) for e in c)
  box=[(a,b) for b in range(B+1) for a in range(-A,A+1)];idx={m:i for i,m in enumerate(box)}
  def vec_(P):
    x=np.zeros(len(box),dtype=np.uint8)
    for m in P:
      if m not in idx: raise ValueError(m)
      x[idx[m]]^=1
    return x
  # Lambda matrix on box
  L=np.array([vec_(Lam(bm(frozenset({m}),D2))) for m in box]).T   # column = image
  # iterate image
  Img=np.eye(len(box),dtype=np.uint8);dims=[]
  for it in range(12):
    Img=(L.astype(int)@Img.astype(int))%2
    R,piv=rref(Img.T.copy());dims.append(len(piv))
    Img=R.T.astype(np.uint8)
  C=[frozenset(box[i] for i in np.nonzero(Img[:,c])[0]) for c in range(Img.shape[1])]
  # K test for elements of C: CT(P/D)=0 ; compute CT map matrix on C basis
  f=[set(x) for x in series_inv(Dc,Nt)]
  def ct(P):
    c=np.zeros(Nt+B+1,dtype=np.uint8)
    for a,b in P:
      for n in range(Nt):
        if -a in f[n]: c[n+b]^=1
    return c[:Nt]
  CT=np.array([ct(P) for P in C])
  r=len(rref(CT)[1]) if len(C) else 0
  return dims,len(C),r
dims,dC,r=core_and_r(Dt_of(MM))
print('VaVb: image dims under Lambda iteration',dims,' core dim',dC,' r = codim of K in core =',r,' => Chevalley-Warning bound k* <=',r+1)
import collections
DT=Dt_of;out=collections.Counter()
for t in range(25):
  Mo=Mmat(stim.Tableau.random(2),stim.Tableau.random(2));M2=[[frozenset(Mo[r][c]) for c in range(4)] for r in range(4)]
  _,dC2,r2=core_and_r(DT(M2));k,_=threshold(Mo);out[(r2+1,k)]+=1
print('random circuits (CW bound r+1, actual k*):',sorted(out.items()))
