import numpy as np,random
exec(open('tmth.py').read().split('t=lambda')[0])
random.seed(5)
def seqf(T,out,a,sym):
  P=2**a; r=[]
  for d in range(P):
    s=0;x=d
    for _ in range(a): s=T[s][x&1]; x>>=1
    r.append(out[s])
  return [0]+[ (r[d]&r[P-d]) if sym=='AND' else (r[d]|r[P-d]) for d in range(1,P)]
found=0
for it in range(120):
  S=random.choice([2,3,4]); T=[[random.randrange(S),random.randrange(S)] for _ in range(S)]; out=[random.randint(0,1) for _ in range(S)]
  sym=random.choice(['AND','OR'])
  vals=[]
  for a in (6,8,10):
    c=seqf(T,out,a,sym); P=len(c)
    vals.append(theta(c)/P)
  c=seqf(T,out,10,sym); P=1024
  chain=[s for s in (1,2,4,8,16,32,64,3,6,12,24) if all(c[(s*k)%P]==0 for k in range(P))]
  if not chain and vals[-1]>0.1:
    print(it,S,T,out,sym,[round(v,3) for v in vals],flush=True); found+=1
print('done',found)
