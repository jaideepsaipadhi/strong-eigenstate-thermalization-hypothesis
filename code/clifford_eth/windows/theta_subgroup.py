import numpy as np
exec(open('tmth.py').read().split('t=lambda')[0])
t=lambda n:bin(n).count('1')%2
for a in (8,9,10):
  P=2**a; c=[0]+[t(d)&t(P-d) for d in range(1,P)]
  full=theta(c)/P
  for s in (2,4,8):
    cs=[c[(s*d)%P] for d in range(P//s)]
    print(a,'s',s,'whole',round(full,4),'subgroup',round(theta(cs)/(P//s),4),flush=True)
