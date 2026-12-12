import os,itertools,numpy as np,pickle,stim
exec(open('/tmp/cl/alpha2.py').read().split("for spec in os.environ")[0])
P_={'I':(0,0),'X':(1,0),'Y':(1,1),'Z':(0,1)}
OFF=1500
def vec(s0,w):
  v=[0]*4
  for i,ch in enumerate(w):
    cell,q=divmod(s0+i,2);x,z=P_[ch];b=1<<(OFF+cell)
    if x: v[q]^=b
    if z: v[2+q]^=b
  return v
res=[]
for k in range(1,5):
  for s0 in (0,1):
    for tt in itertools.product('IXYZ',repeat=k):
      w=''.join(tt)
      if w[0]=='I' or w[-1]=='I': continue
      v=vec(s0,w);x=v;cs=[]
      for n in range(1,300): x=step(x);cs.append(form(v,x))
      st=[s for s in (1,2,3,4,5,6,7,8,9,12,15,16,24,32) if not any(cs[s-1::s])]
      if not st: continue
      s=st[0]
      vals=[]
      for q in (16,32,64):
        T,Dd=ringD(w,s0,q)
        S=[t for t in range(0,min(q//2,T),s)]
        if any(Dd[(b-a)%T] for a in S for b in S): vals.append('noncomm');continue
        Tt,val=th3(w,s0,q,S);vals.append((round(len(S)/Tt,3),val))
      res.append((w,s0,s,vals));print(w,s0,'step',s,vals,flush=True)
