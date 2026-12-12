import sys,os,itertools
circ=os.environ['CIRC'];sys.argv=['x',circ,'1']
exec(open('/tmp/cl/gen_ss.py').read().split('T0=time.time()')[0])
import numpy as np
from scipy.optimize import linprog
P_={'I':(0,0),'X':(1,0),'Y':(1,1),'Z':(0,1)}
def ringD(w,s0,q):
  mask=(1<<q)-1;rot=lambda x,e: ((x<<(e%q))|(x>>(q-e%q)))&mask if e%q else x
  v=[0]*4
  for i,ch in enumerate(w):
    cell,qq=divmod(s0+i,2);cell%=q;x,z=P_[ch]
    if x: v[qq]^=1<<cell
    if z: v[2+qq]^=1<<cell
  orb=[v];x=v
  while True:
    x=[ __import__('functools').reduce(lambda a,b:a^b,[rot(x[c],e) for c in range(4) for e in M[r][c]],0) for r in range(4)]
    if x==v or len(orb)>20000: break
    orb.append(x)
  fr=lambda a,b:(bin(a[0]&b[2]).count('1')+bin(a[1]&b[3]).count('1')+bin(a[2]&b[0]).count('1')+bin(a[3]&b[1]).count('1'))&1
  return len(orb),[fr(v,o) for o in orb]
def theta(T,D):
  H=T//2;w=np.array([1]+[2]*(H-1)+([1] if T%2==0 else [2]),float)
  x=np.arange(H+1);C=np.cos(2*np.pi*np.outer(np.arange(H+1),x)/T)*w
  bounds=[(1,1)]+[(0,0) if D[d] else (None,None) for d in range(1,H+1)]
  r=linprog(-w,A_ub=-C,b_ub=np.zeros(H+1),bounds=bounds,method='highs');return -r.fun
K=int(os.environ.get('K','4'))
for k in range(1,K+1):
  for s0 in (0,1):
    for tt in itertools.product('IXYZ',repeat=k):
      w=''.join(tt)
      if w[0]=='I' or w[-1]=='I': continue
      v=vec(s0,w);x=v;fail={4:False,8:False,16:False,32:False}
      cs=[]
      for n in range(1,512):
        x=step(x);cs.append(form(v,x))
      if any(not any(cs[p-1::p]) for p in (1,2,4,8,16,32)): continue  # chain holds at some p
      out=[]
      for q in (32,64,128,256):
        T,Dd=ringD(w,s0,q);out.append(round((theta(T,Dd)/T)**.5,3))
      print(w,s0,'thermal-candidate; sqrt(theta/T) at 32..256 cells:',out,flush=True)
