import itertools,time,sys
exec(open('/home/claude/strong-eigenstate-thermalization-hypothesis/code/clifford_eth/windows/fastc.py').read().split('\nfor')[0])
N=int(sys.argv[2]);k=int(sys.argv[1]);t=time.time();hits=[]
for s0 in (0,1):
  for tt in itertools.product('IXYZ',repeat=k):
    w=''.join(tt)
    if w[0]=='I' or w[-1]=='I': continue
    c=cseq('I'*s0+w,N)
    for p in (4,8,16,32):
      if not any(c[p::p]): hits.append((w,s0,p));break
print('window',k,'chain c(pk)=0 for n<',N,':',hits,f'{time.time()-t:.0f}s',flush=True)
