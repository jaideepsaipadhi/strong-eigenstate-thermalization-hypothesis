import sys,itertools,os
os.environ['QCA_POWER']='3'
sys.argv=['x','rand_7','1']
exec(open('/tmp/cl/bexc_all.py').read().split("summ=Counter()")[0].replace("circ=sys.argv[1];KK=int(sys.argv[2])\nsys.argv=['x',circ,'1']",""))
summ=Counter()
for k in range(1,6):
  for s0 in (0,1):
    for tt in itertools.product('IXYZ',repeat=k):
      w=''.join(tt)
      if w[0]=='I' or w[-1]=='I': continue
      v=vec(s0,w);x=v;ok=True
      for n in range(1,128):
        x=step(x)
        if n%4==0 and form(v,x): ok=False;break
      if not ok: continue
      r,ns=counts(D(D(Bs(v),0),0),18)
      summ[(ns,tuple(r[-4:]))]+=1
print('rand_7 U^3 chain strings (closure size, exception counts a=17..20):',dict(summ))
