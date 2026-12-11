import sys;sys.path.insert(0,'/tmp/cl');from drive import *
import itertools,time
def ring_U(tA,tB,L):
  T=stim.Tableau(L)
  for j in range(0,L,2): T.append(tA,[j,j+1])
  for j in range(1,L,2): T.append(tB,[j,(j+1)%L])
  return T.inverse()
def analyze(Ui,L,O,p,maxn=4000):
  Up=Ui
  for _ in range(p-1): Up=Up*Ui
  gens=[O];cur=O;n=0
  while True:
    cur=Up(cur);n+=1
    if cur==O: closure=+1;break
    if cur==-O: closure=-1;break
    if n>=maxn: return 'open'
    gens.append(cur)
  if not all(O.commutes(g) for g in gens): return 'noncommuting'
  basis=[];minus=False
  for g in gens:
    v=np.concatenate(g.to_numpy()).astype(np.uint8);pp=g
    for col,bv,bp in basis:
      if v[col]: v^=bv;pp=pp*bp
    if not v.any():
      if pp.sign!=1: minus=True
      continue
    col=int(np.argmax(v));nb=[]
    for c2,bv2,bp2 in basis:
      if bv2[col]: bv2=bv2^v;bp2=bp2*pp
      nb.append((c2,bv2,bp2))
    basis=nb+[(col,v,pp)]
  if closure==-1: return 'closure-'
  return 'minusI' if minus else 'ok'
Va=np.kron(I2,S@H)@iSW;Vb=np.kron(S@H,S@H)@iSW
circuits=[('VaVb',stim.Tableau.from_unitary_matrix(Va,endian='big'),stim.Tableau.from_unitary_matrix(Vb,endian='big'))]
for i in range(6): circuits.append((f'rand{i}',stim.Tableau.random(2),stim.Tableau.random(2)))
t0=time.time()
for name,tA,tB in circuits:
  Mo=Mmat(tA,tB);k,bad=threshold(Mo)
  if not bad: print(name,'no flags');continue
  ps=sorted(set(f for *_,f in bad))
  for L in (32,64):
    Ui=ring_U(tA,tB,L);cnt=collections.Counter()
    for kk,s0,word,p in bad:
      O=stim.PauliString(L)
      for i,c in enumerate(word): O[(s0+i)%L]=c
      cnt[analyze(Ui,L,O,p)]+=1
    print(name,'L',L,'flagged strings:',len(bad),'outcomes:',dict(cnt),f'[{time.time()-t0:.0f}s]',flush=True)

def value(Ui,L,O,p,maxn=4000):
  Up=Ui
  for _ in range(p-1): Up=Up*Ui
  gens=[O];cur=O;n=0
  while True:
    cur=Up(cur);n+=1
    if cur==O: break
    if cur==-O or n>=maxn: return None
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
  def member(q):
    v=np.concatenate(q.to_numpy()).astype(np.uint8);pp=q
    for col,bv,bp in basis:
      if v[col]: v^=bv;pp=pp*bp
    return 0 if v.any() else int(pp.sign.real)
  val=1;c=O
  for j in range(1,p): c=Ui(c);val+=member(c)
  return val/p
if False: print('--- doubling trick: v -> v + tau^(p cells) v for strings whose own orbit group contains -I or closes with sign - ---')
for name,tA,tB in circuits[1:]:
  Mo=Mmat(tA,tB);k,bad=threshold(Mo)
  if not bad: continue
  L=64;Ui=ring_U(tA,tB,L);cnt=collections.Counter()
  for kk,s0,word,p in bad:
    O=stim.PauliString(L)
    for i,c in enumerate(word): O[(s0+i)%L]=c
    a=analyze(Ui,L,O,p)
    if a not in ('minusI','closure-'): continue
    O2=O.copy()
    for i,c in enumerate(word): O2[(s0+i+2*p)%L]=c   # shift by p cells = 2p sites
    if any(O[(s0+i+2*p)%L] for i in range(len(word))): cnt['overlap']+=1;continue
    v=value(Ui,L,O2,p);cnt[('fixed',v)]+=1
  print(name,'bad-sign strings after doubling:',dict(cnt))

print('--- value check on large power-of-two rings: is <O\'> exactly 1/p? ---')
tot=collections.Counter()
for name,tA,tB in circuits[1:]:
  Mo=Mmat(tA,tB);k,bad=threshold(Mo)
  if not bad: continue
  L=256;Ui=ring_U(tA,tB,L)
  for kk,s0,word,p in bad[:60]:
    O=stim.PauliString(L)
    for i,c in enumerate(word): O[(s0+i)%L]=c
    sh=2*p*((len(word)+2*p)//(2*p)+1)
    O2=O.copy()
    for i,c in enumerate(word): O2[(s0+i+sh)%L]=c
    v=value(Ui,L,O2,p)
    if v is not None: tot['exact 1/p' if abs(v-1/p)<1e-9 else ('other',v,p)]+=1
    else: tot['inconsistent (non-nilpotent type?)']+=1
print(dict(tot))
