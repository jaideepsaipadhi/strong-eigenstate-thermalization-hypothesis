import numpy as np,random
exec(open('aut.py').read().split('found=0')[0])
random.seed(5); want={5,16,19,21,54,78,107,118}
for it in range(120):
  S=random.choice([2,3,4]); T=[[random.randrange(S),random.randrange(S)] for _ in range(S)]; out=[random.randint(0,1) for _ in range(S)]
  sym=random.choice(['AND','OR'])
  if it not in want: continue
  print(it,[round(theta(seqf(T,out,a,sym))/2**a,3) for a in (5,7,9,10)],T,out,sym,flush=True)
