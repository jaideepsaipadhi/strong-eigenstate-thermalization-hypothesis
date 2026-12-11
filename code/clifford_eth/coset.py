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
for name,lay in [('VaVb',lv),('4-layer',ln)]:
  for L in (16,32,64,128):
    t0=time.time();Tab=ring_tab(lay,L);M=symplectic_matrix(lay,L);I=np.eye(2*L,dtype=np.uint8)
    P=M.copy();T=1
    while not (P==I).all(): P=(P.astype(np.int64)@M%2).astype(np.uint8);T+=1
    Th=Tab**(T//2);S=mpow(M,T//2)
    Fix=nullspace((S^I))           # basis of fixed vectors (as (x|z) column-convention vectors)
    # sign character on Fix: s(P) = +1 if Th(P)==+P else -1
    J=np.zeros((2*L,2*L),dtype=np.uint8);J[:L,L:]=np.eye(L,dtype=np.uint8);J[L:,:L]=np.eye(L,dtype=np.uint8)
    rows=[];rhs=[]
    for f in Fix:
      p=vec2ps(f,L);img=Th(p)
      assert img==p or img==-p
      rows.append((J@f)%2);rhs.append(0 if img==p else 1)     # <Q,f>=1 iff sign -1 ; symplectic form <Q,f>=Q^T J f
    q=solve(np.array(rows),np.array(rhs,dtype=np.uint8))
    Im=[ (S^I)[:,c] for c in range(2*L) if (S^I)[:,c].any()]
    # basis of Im(S-I)
    imb=[];
    for v in Im:
      cand=imb+[v]
      if len(nullspace(np.array(cand).T))==0: imb=cand
      if len(imb)==2: break
    cos=[q, q^imb[0], q^imb[1], q^imb[0]^imb[1]]
    wts=[vec2ps(c,L).weight for c in cos]
    print(f'{name} L={L} (T={T}): the only Paulis O with tr(U^(T/2) O) != 0 have weights {sorted(wts)}  [{time.time()-t0:.0f}s]',flush=True)
