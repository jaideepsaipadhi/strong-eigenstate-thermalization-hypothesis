import sys
sys.argv=['x','XYZXY','0']
exec(open('/tmp/cl/ringauto.py').read().split('word,s0=sys.argv')[0])
src=open('/tmp/cl/ringclq.py').read().split('for word,s0 in')[0].replace('  # greedy clique','  return T,D\n  # greedy clique')
exec(src)
def val(st,n,a):
  x=st
  for i in range(a): x=D(x,(n>>i)&1)
  s=ext(x,(n>>a)+1); return len(s[n>>a])%2
for word,s0 in (('XYZXY',0),('XXZXIX',1),('ZZZXY',0)):
  st=Bs(word,s0)
  for a in (5,6):
    T,Dr=run(word,s0,2**a)
    mism=sum(val(st,n,a)!=Dr[n] for n in range(T))
    print(word,s0,'ring',2**a,'T',T,'automaton vs direct mismatches:',mism,flush=True)
