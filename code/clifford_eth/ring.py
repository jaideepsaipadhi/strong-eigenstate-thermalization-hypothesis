import sys;sys.path.insert(0,'/tmp/cl');from drive import *
exec(open('/tmp/cl/const.py').read().split("print('VaVb: gcd")[0].split("exec(open('/tmp/cl/kern.py')")[0])
src=open('/tmp/cl/const.py').read();exec(src[src.index("import collections"):src.index("print('VaVb: gcd")].replace("import collections","import collections\nexec(open('/tmp/cl/kern.py').read().split('K,Dc=kernel(MM)')[0])"))
import time
def ring_test(tA,tB,word,s0,p,L,maxn=3000):
  T=stim.Tableau(L)
  for j in range(0,L,2): T.append(tA,[j,j+1])
  for j in range(1,L,2): T.append(tB,[j,(j+1)%L])
  Ui=T.inverse();Up=Ui
  for _ in range(p-1): Up=Up*Ui
  O=stim.PauliString(L)
  for i,c in enumerate(word): O[(s0+i)%L]=c
  gens=[O];cur=O;n=0
  while True:
    cur=Up(cur);n+=1
    if cur==O or cur==-O or n>=maxn: break
    gens.append(cur)
  if cur!=O: return False
  if not all(O.commutes(g) for g in gens): return False
  # -I check via elimination with signs
  basis=[]
  for g in gens:
    v=np.concatenate(g.to_numpy()).astype(np.uint8);pp=g
    for col,bv,bp in basis:
      if v[col]: v^=bv;pp=pp*bp
    if not v.any():
      if pp.sign!=1: return False
      continue
    col=int(np.argmax(v));nb=[]
    for c2,bv2,bp2 in basis:
      if bv2[col]: bv2=bv2^v;bp2=bp2*pp
      nb.append((c2,bv2,bp2))
    basis=nb+[(col,v,pp)]
  return True
t0=time.time();res=[]
while time.time()-t0<100 and len(res)<15:
  tA,tB=stim.Tableau.random(2),stim.Tableau.random(2);Mo=Mmat(tA,tB)
  M2=[[frozenset(Mo[r][c]) for c in range(4)] for r in range(4)]
  if content(M2).bit_length()>1: continue
  k,bad=threshold(Mo)
  if not bad: continue
  kk,s0,word,p=bad[0]
  goodL=[L for L in range(max(8,2*len(word)+2),97,2) if ring_test(tA,tB,word,s0,p,L)]
  res.append((word,p,goodL[:8],len(goodL)))
for r in res: print(r)
print('circuits with some ring L<=96 giving the eigenstate violation:',sum(1 for r in res if r[3]),'/',len(res))
