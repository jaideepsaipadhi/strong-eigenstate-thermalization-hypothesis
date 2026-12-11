exec(open("/tmp/cl/fix.py").read().split("for name,lay in")[0])
def ring_tab(lay,L):
  T=stim.Tableau(L)
  for t,off in lay:
    for j in range(off,L,2): T.append(t,[j,(j+1)%L])
  return T
def vec2ps(v,L):
  p=stim.PauliString(L)
  for j in range(L): p[j]='_XZY'[int(v[j])+2*int(v[L+j])]
  return p
def ps2vec(p,L):
  xs,zs=p.to_numpy();return np.concatenate([xs,zs]).astype(np.uint8)
def nullspace(A):
  A=A.copy()%2;m,n=A.shape;piv=[];r=0
  for c in range(n):
    nz=np.nonzero(A[r:,c])[0]
    if len(nz)==0: continue
    p=r+nz[0];A[[r,p]]=A[[p,r]];oth=np.nonzero(A[:,c])[0];oth=oth[oth!=r];A[oth]^=A[r];piv.append(c);r+=1
    if r==m: break
  free=[c for c in range(n) if c not in piv];B=[]
  for f in free:
    x=np.zeros(n,dtype=np.uint8);x[f]=1
    for i,c in enumerate(piv): x[c]=A[i,f]
    B.append(x)
  return B
def solve(A,b):
  Aug=np.concatenate([A%2,b[:,None]%2],1).astype(np.uint8);m,n=A.shape;piv=[];r=0
  for c in range(n):
    nz=np.nonzero(Aug[r:,c])[0]
    if len(nz)==0: continue
    p=r+nz[0];Aug[[r,p]]=Aug[[p,r]];oth=np.nonzero(Aug[:,c])[0];oth=oth[oth!=r];Aug[oth]^=Aug[r];piv.append(c);r+=1
    if r==m: break
  if any(Aug[i,-1] for i in range(r,m)): return None
  x=np.zeros(n,dtype=np.uint8)
  for i,c in enumerate(piv): x[c]=Aug[i,-1]
  return x
