import sys,itertools
sys.argv=['x','four_layer_window5_circuit','1']
exec(open('/tmp/cl/bexc_all.py').read().split("summ=Counter()")[0].replace("circ=sys.argv[1];KK=int(sys.argv[2])\nsys.argv=['x',circ,'1']",""))
Mg=M
src=open('/tmp/cl/val.py').read().split("P={'I'")[0].replace("M=pickle.load(open('/tmp/cl/M.pkl','rb'))","M=Mg")
exec(src)
Pp={'I':(0,0),'X':(1,0),'Y':(1,1),'Z':(0,1)}
def vecu(s0,word):
  v=[0]*4
  for i,ch in enumerate(word):
    cell,q=divmod(s0+i,2);x,z=Pp[ch];yy=ypow(cell)
    if x: v[q]^=yy
    if z: v[2+q]^=yy
  return v
def val(w):
  m=K
  for x in w:
    if x: m=min(m,(x&-x).bit_length()-1)
  return m
mv_=lambda v:[ __import__('functools').reduce(lambda a,b:a^b,[cm(N[r][c],v[c]) for c in range(4)],0) for r in range(4)]
for k in range(6,10):
  for s0 in (0,1):
    for tt in itertools.product('IXYZ',repeat=k):
      w=''.join(tt)
      if w[0]=='I' or w[-1]=='I': continue
      v=vec(s0,w);x=v;ok=True
      for n in range(1,256):
        x=step(x)
        if n%4==0 and form(v,x): ok=False;break
      if not ok: continue
      s=D(D(Bs(v),0),0);r_,ns=counts(s,12)
      if r_[-1]!=4: continue
      W=[vecu(s0,w)]
      for n in range(100): W.append(mv_(W[-1]))
      fv=[val(z) for z in W]
      cs=[c for c in range(-2,9) if all(fv[n]>=(n+c)//2 for n in range(1,100))]
      # ring value at n=q (h=1 after a zeros) along D0 cycle from raw Bs
      x0=Bs(v);seen=[]
      while x0 not in seen: seen.append(x0);x0=D(x0,0)
      i=seen.index(x0);cq=[f(st)[1] for st in seen[i:]]
      print(w,s0,'f[1:12]',fv[1:12],'lower-bound offsets c (val>=floor((n+c)/2) for all 1<=n<100):',cs[-1:] ,'| c_ring(q) on D0 cycle:',cq)
