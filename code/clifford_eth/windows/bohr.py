import numpy as np,random
exec(open('aut.py').read().split('found=0')[0])
random.seed(5)
rows=[]
for it in range(120):
  S=random.choice([2,3,4]); T=[[random.randrange(S),random.randrange(S)] for _ in range(S)]; out=[random.randint(0,1) for _ in range(S)]
  sym=random.choice(['AND','OR'])
  a=9; c=seqf(T,out,a,sym); P=len(c)
  th=theta(c)/P
  best=0
  for s in (1,2,4,8,16,32,3,6,12):
    m=P//s
    # window: largest W with c(s*j)=0 for 0<j<W  -> clique {0..W-1}*s, density W/P
    W=1
    while W<m and c[(s*W)%P]==0: W+=1
    best=max(best,W/P)
    # a.e. chain: density of commuting in sZ (as lower-bound proxy for alpha via subgroup minus exceptions)
    dens=1-sum(c[(s*j)%P] for j in range(m))/m
    if dens>0.97: best=max(best,dens/s)
  rows.append((it,round(th,3),round(best,3)))
bad=[r for r in rows if r[1]>0.08 and r[2]<r[1]/3]
print('cases',len(rows),'theta>0.08:',sum(r[1]>0.08 for r in rows),'unexplained (bohr<theta/3):',bad)
