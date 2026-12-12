import os,itertools
exec(open('/tmp/cl/r7.py').read().split("def theta")[0])
def supp_profile(w,s0,q):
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
  T=len(orb);sz=[bin(o[0]|o[1]|o[2]|o[3]).count('1') for o in orb]
  return T,sz
rho=max(abs(e) for r in M for c in r for e in c)
for spec in os.environ['STRS'].split(','):
  w,s0=spec.split(':');s0=int(s0)
  for q in (64,128,256):
    T,sz=supp_profile(w,s0,q);W=q//8
    cone=min(q, (len(w)//2+2)+2*rho*W)
    mid=sz[W:T-W] if T>2*W else []
    print(w,s0,'q',q,'T',T,'window cone size',cone,'| min support for n in [W,T-W]:',min(mid) if mid else None,'| #n with support<=cone:',sum(1 for z in mid if z<=cone),flush=True)
