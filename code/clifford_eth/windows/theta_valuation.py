import numpy as np
exec(open('tmth.py').read().split('t=lambda')[0])
def v2(x):
  k=0
  while x%2==0: x//=2;k+=1
  return k
for a in range(4,11):
  P=2**a
  for name,f in (('Veven',lambda d:v2(d)%2==1),('Vodd',lambda d:v2(d)%2==0)):
    c=[0]+[int(f(d)) for d in range(1,P)]
    print(a,name,round(theta(c)/P,4),flush=True)
