exec(open("/tmp/cl/cosetlib.py").read())
import itertools
J_cache={}
def coset_minweight(Tab,M,L,t):
  I=np.eye(2*L,dtype=np.uint8);S=mpow(M,t);D=S^I;Fix=nullspace(D)
  J=np.zeros((2*L,2*L),dtype=np.uint8);J[:L,L:]=np.eye(L,dtype=np.uint8);J[L:,:L]=np.eye(L,dtype=np.uint8)
  Th=Tab**t;rows=[];rhs=[]
  for f in Fix:
    p=vec2ps(f,L);img=Th(p);rows.append((J@f)%2);rhs.append(0 if img==p else 1)
  q=solve(np.array(rows),np.array(rhs,dtype=np.uint8))
  if q is None: return None
  # basis of Im(S-I)
  imb=[]
  for col in range(2*L):
    v=D[:,col]
    if not v.any(): continue
    cand=imb+[v]
    if len(nullspace(np.array(cand).T))==0: imb=cand
  c=len(imb);best=None
  if c>16: return ('codim',c)
  for coeffs in itertools.product((0,1),repeat=c):
    v=q.copy()
    for a,bv in zip(coeffs,imb):
      if a: v^=bv
    w=vec2ps(v,L).weight
    if w>0 and (best is None or w<best): best=w
  return best
for name,lay in [('VaVb',lv),('4-layer',ln)]:
  for L in (12,20,24,28,40,48):
    t0=time.time();Tab=ring_tab(lay,L);M=symplectic_matrix(lay,L);I=np.eye(2*L,dtype=np.uint8)
    P=M.copy();T=1
    while not (P==I).all(): P=(P.astype(np.int64)@M%2).astype(np.uint8);T+=1
    Pt=np.eye(2*L,dtype=np.uint8);low=[]
    for t in range(1,T):
      Pt=(Pt.astype(np.int64)@M%2).astype(np.uint8);c=gf2_rank(Pt^I)
      if c<=12: low.append((t,c))
    mw=[]
    for t,c in low[:40]:
      if time.time()-t0>12: break
      mw.append((c,coset_minweight(Tab,M,L,t)))
    minw=min((w for c,w in mw if isinstance(w,int)),default=None)
    print(f'{name} L={L} T={T}: {len(low)} times with codim<=12; (codim, min weight of a non-identity Pauli with nonzero trace) e.g. {sorted(set(mw))[:6]}; overall min weight {minw}',flush=True)
