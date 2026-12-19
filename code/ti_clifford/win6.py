import sys,itertools,time
sys.argv=['x','four_layer_window5_circuit','1']
exec(open('/tmp/cl/gen_ss.py').read().split('T0=time.time()')[0])
from collections import deque
def witness(st,cap=4000):
  # BFS over digit strings from st; output 1 iff 0 in R0
  seen={st};dq=deque([st])
  while dq:
    x=dq.popleft()
    if 0 in x[0]: return True
    for d in (0,1):
      y=D(x,d)
      if y not in seen:
        if len(seen)>cap: return None
        seen.add(y);dq.append(y)
  return False   # closed, no 1 => chain at this level
T0=time.time();bad=[];unk=[];n=0
for k in range(6,7):
  for s0 in (0,1):
    for tt in itertools.product('IXYZ',repeat=k):
      w=''.join(tt)
      if w[0]=='I' or w[-1]=='I': continue
      n+=1
      s=Bs(vec(s0,w))
      for _ in range(2): s=D(s,0)          # times multiple of 4
      lv=[s]
      for i in range(20): lv.append(D(lv[-1],0))
      # find cycle start: smallest i<=16 with lv[i+4]==lv[i]
      cyc=next((i for i in range(17) if lv[i+4]==lv[i]),None)
      if cyc is None: unk.append((w,s0,'nocycle'));continue
      for i in range(cyc+4):
        r=witness(lv[i])
        if r is False: bad.append((w,s0,i));break
        if r is None: unk.append((w,s0,i));break
print('strings',n,'chain',bad,'unresolved',unk,f'{time.time()-T0:.0f}s')
