exec(open('/tmp/cl/bm.py').read().split("H=hseries(MM)")[0])
import random,collections
def binoms(MM,Nt=300,K=5,Bmax=8):
  f=series_inv(Dt_of(MM),Nt);h={k:np.array([1 if k in f[n] else 0 for n in range(Nt)],dtype=np.uint8) for k in range(-K,K+1)}
  zero=[k for k in h if not h[k].any()];rel=[]
  for a in range(-K,K+1):
    for c in range(-K,K+1):
      if a==c or a in zero or c in zero: continue
      for b in range(0,Bmax+1):
        sh=np.zeros(Nt,dtype=np.uint8);sh[b:]=h[c][:Nt-b]
        if (h[a][:Nt-10]==sh[:Nt-10]).all(): rel.append((a,c,b))
  return zero,rel
#print('VaVb:',binoms(MM))
stat=collections.Counter();nobin=0
if False:
 random.seed(7);stat=collections.Counter();nobin=0
for t in range(40):
  Mo=Mmat(stim.Tableau.random(2),stim.Tableau.random(2));M2=[[frozenset(Mo[r][c]) for c in range(4)] for r in range(4)]
  z,rel=binoms(M2)
  if not rel and not [k for k in z if k!=0]: nobin+=1
  for a,c,b in rel: stat[(a+c,b)]+=1
print('random circuits with neither binomial h_a=t^b h_c nor vanishing h_k:',nobin,'/40')
print('binomial relations by (a+c, b):',dict(stat.most_common(12)))
random.seed(7)
for t in range(10):
  Mo=Mmat(stim.Tableau.random(2),stim.Tableau.random(2));M2=[[frozenset(Mo[r][c]) for c in range(4)] for r in range(4)]
  z,rel=binoms(M2);Dc=Dt_of(M2)
  nz=[k for k in z if k!=0]
  print(' | '.join(f't^{j}:[{show(Dc[j])}]' for j in range(5)),'\n     zero h:',nz,' rels(a,c,b):',[r for r in rel if r[0]<r[1]][:4])
