import sys
sys.argv=['x','XYZXY','0']
exec(open('/tmp/cl/ringauto.py').read().split('word,s0=sys.argv')[0])
exec("L="+open('/tmp/cl/w7ring.py').read().split('L=')[1].split('\n')[0])
L=[('XIYYZY',1),('YXIYYZ',1),('XXZXIX',1)]+L
from collections import deque
for w,s0 in L:
  st=Bs(w,s0);s=D(D(st,0),0)
  seen={(s,False)};Q=deque([(s,False,2)]);bad=0;zp=set()
  while Q:
    x,one,dp=Q.popleft();fx=f(x)
    if one and any(fx): bad+=1
    if not one: zp.add(fx)
    for d in (0,1):
      yy=(D(x,d),one or d==1)
      if yy not in seen and len(seen)<50000: seen.add(yy);Q.append((yy[0],yy[1],dp+1))
  print(w,s0,'states',len(seen),'bad',bad,'zero-path patterns',zp,flush=True)
