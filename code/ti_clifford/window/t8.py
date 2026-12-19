import sys,time;sys.path.insert(0,'.')
from wincert import *
raw=open("Mraw.txt").read()
M=[[Z]*4 for _ in range(4)]
for tok in raw.split():
  a,c,es=tok.split(':');M[int(a)][int(c)]=frozenset(int(e) for e in es.split(',') if e)
# symplectic check: M(y^-1)^T J M = J
def conj(p): return frozenset(-e for e in p)
J=[[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]]
ok=True
for i in range(4):
  for j in range(4):
    acc=Z
    for k in range(4):
      for l in range(4):
        if J[k][l]: acc=acc^pmul(conj(M[k][i]),M[l][j])
    if acc!=(ONE if J[i][j] else Z): ok=False
print('symplectic',ok)
Q=QCA(M); print('charpoly',[sorted(c) for c in Q.coef])
from collections import Counter
W=int(sys.argv[1])
T=time.time();C=Counter();bad=[]
for cells in strings(Q,W):
  if len(cells)!=W: continue
  r=cert(Q,vec(Q,cells));k=r if isinstance(r,str) else r[0];C[k]+=1
  if k!='pump': bad.append((cells,r))
print('cells',W,dict(C),bad[:4],f'{time.time()-T:.0f}s',flush=True)
