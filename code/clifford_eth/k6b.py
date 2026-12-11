exec(open('/tmp/cl/k6.py').read().split("L=2*(2*800+20)")[0].replace("cmax=32","cmax=32") )
T1=time.time();res=collections.Counter() if 'collections' in dir() else None
import collections;res=collections.Counter();left=[]
for w,s0,v in bad:
  if time.time()-T1>70: left.append(w);continue
  r=any_clique(Lazy(C,v),cmax=160)
  res['ext clique' if r else 'none']+=1
  if not r: left.append((w,s0))
print('k=6 unresolved after extended search (c<=160):',dict(res),'still open:',left[:6])
