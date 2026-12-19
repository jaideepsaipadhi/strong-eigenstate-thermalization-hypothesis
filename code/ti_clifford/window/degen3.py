import sys;sys.path.insert(0,'.')
exec(open('degen.py').read().split("res=defaultdict(Counter)")[0])
import numpy as np
res=defaultdict(Counter)
for line in open('gates.txt'):
  tok=line.split();cnt=int(tok[1])
  M=[[Z]*4 for _ in range(4)]
  for t in tok[2:]:
    a,c,es=t.split(':');M[int(a)][int(c)]=frozenset(int(e) for e in es.split(',') if e)
  chi=charpoly(M)
  refl=all(frozenset(-e for e in v)==v for v in chi.values())
  if refl: continue
  M1=np.array([[len(M[i][j])%2 for j in range(4)] for i in range(4)])
  P=M1.copy();o=1
  while not (P==np.eye(4,dtype=int)).all(): P=(P@M1)%2;o+=1
  # charpoly at y=1 (F2)
  c1=''.join(str(len(chi.get(k,Z))%2) for k in range(4,-1,-1))
  cls='all15' if cnt==15 else ('0-2' if cnt<=2 else 'mid')
  res[cls][(o,c1)]+=1
for k,v in res.items(): print(k,sorted(v.items(),key=lambda x:-x[1])[:8])
