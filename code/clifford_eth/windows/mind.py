exec(open('/tmp/cl/ringclq.py').read().split('for word,s0 in')[0].replace("  # greedy clique","  return T,D\n  # greedy clique"))
for word,s0 in (('XXZXIX',1),('XIYYZY',1),('XYZXY',0),('ZZZXY',0)):
  out=[]
  for q in (32,64,128,256,512,1024):
    T,D=run(word,s0,q)
    d=min(d for d in range(1,T+1) if T%d==0 and not any(D[0::d]))
    out.append((q,T,d))
  print(word,s0,'(cells,T,min isotropic step d)',out,flush=True)
