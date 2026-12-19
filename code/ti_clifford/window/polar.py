import sys,random;sys.path.insert(0,'.')
from wincert import *
rows="""0,1 2 1 1
-2,-1,1 1,2 0,1 -1,0,1
1 1,2 -2,-1,0,1 -1,2
-2,0,1 2 -2,1 0,1""".split('\n')
M=[[frozenset(int(e) for e in c.split(',')) if c!='-' else Z for c in r.split()] for r in rows]
Q=QCA(M)
def xor(a,b): return tuple(x^y for x,y in zip(a,b))
def desc(s,k):
  for _ in range(k): s=Q.D(s,0)
  return s
def rnd_cells(w):
  while True:
    cs=[(tuple(random.randint(0,1) for _ in range(2)),tuple(random.randint(0,1) for _ in range(2))) for _ in range(w)]
    if any(cs[0][0]+cs[0][1]) and any(cs[-1][0]+cs[-1][1]): return cs
random.seed(1);zero=0;tot=0;nz=[]
for trial in range(40):
  wu=random.randint(1,3);ww=random.randint(1,3);off=random.randint(-3,3)
  u=vec(Q,rnd_cells(wu));w=vec(Q,rnd_cells(ww))
  w=[(x<<off) if off>=0 else (x>>-off) for x in w]
  uw=[a^b for a,b in zip(u,w)]
  beta=xor(xor(Q.Bs(uw,R=120),Q.Bs(u,R=120)),Q.Bs(w,R=120))
  s=desc(beta,40);t=desc(s,8)   # period 4 divides 8
  tot+=1
  if all(len(x)==0 for x in s): zero+=1
  else: nz.append(sum(len(x) for x in s))
print('cross term descends to 0 in',zero,'/',tot,' ; nonzero sizes',nz[:10])
