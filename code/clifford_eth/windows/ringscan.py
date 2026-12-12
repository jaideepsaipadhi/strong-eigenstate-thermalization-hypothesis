import itertools,sys,time
src=open('/tmp/cl/ringclq.py').read().split('for word,s0 in')[0].replace('  # greedy clique','  return T,D\n  # greedy clique')
exec(src)
q=int(sys.argv[2]);t0=time.time()
for k in map(int,sys.argv[1].split(',')):
  hits=[]
  for s0 in (0,1):
    for tt in itertools.product('IXYZ',repeat=k):
      w=''.join(tt)
      if w[0]=='I' or w[-1]=='I': continue
      T,D=run(w,s0,q)
      for p in (4,8,16):
        if T%p==0 and sum(D[0::p])<=2: hits.append((w,s0,p,sum(D[0::p])));break
  print('ring',q,'cells window',k,'strings with |D ∩ pZ|<=2:',len(hits),hits[:16],f'{time.time()-t0:.0f}s',flush=True)
