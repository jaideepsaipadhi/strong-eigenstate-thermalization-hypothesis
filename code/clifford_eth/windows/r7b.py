import sys,os
sys.argv=['x','rand_7','1']
exec(open('/tmp/cl/gen_ss.py').read().split('T0=time.time()')[0].replace("OFF=1500","OFF=20000"))
for w,s0 in (('XX',0),('Y',1),('XXY',0),('YXZ',0),('Z',0)):
  v=vec(s0,w);x=v;cs=[]
  for n in range(1,4097): x=step(x);cs.append(form(v,x))
  ps=[p for p in (1,2,4,8,16,32,64,128,256,512) if not any(cs[p-1::p])]
  ones=[n for n in range(1,4097) if cs[n-1]]
  print(w,s0,'chain holds at p in',ps,'| #anticommuting n<=4096:',len(ones),'first:',ones[:12],'| 2-adic vals of these:',sorted(set((n&-n).bit_length()-1 for n in ones)))
