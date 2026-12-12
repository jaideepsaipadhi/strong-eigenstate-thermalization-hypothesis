exec(open('/tmp/cl/w10.py').read().split("T0=time.time();tab=Counter()")[0].replace("KK=int(sys.argv[1]);",""))
import itertools
vs=set()
for KK in (9,):
  for s0 in (0,1):
    for tt in itertools.product('IXYZ',repeat=KK):
      w=''.join(tt)
      if w[0]=='I' or w[-1]=='I': continue
      v=vec(s0,w);x=v;ok=True
      for n in range(1,256):
        x=step(x)
        if n%4==0 and form(v,x): ok=False;break
      if not ok: continue
      if ring_rank(w,s0,64)<128 and cq(v)==(0,):
        vs.add(tuple(bin(c).count('1')%2 for c in v))
print('distinct v(1) (X0,X1,Z0,Z1 parities) among r<2q strings with c_ring(q)=0:',vs)
# rank
B=[int(''.join(map(str,t)),2) for t in vs];piv={}
r=0
for b in B:
  while b:
    h=b.bit_length()-1
    if h in piv: b^=piv[h]
    else: piv[h]=b;r+=1;break
print('span dim',r)
