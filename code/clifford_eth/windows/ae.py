import numpy as np
exec(open('aut.py').read().split('found=0')[0])
cases={91:(4,[[3,3],[3,0],[1,2],[1,2]],[0,1,0,1]),94:(3,[[2,1],[0,1],[0,0]],[1,0,0]),19:(4,[[0,3],[1,3],[2,2],[0,1]],[0,1,0,0]),22:(3,[[1,1],[1,0],[2,2]],[1,0,1])}
for k,(S,T,out) in cases.items():
  for a in (6,8,10,11):
    c=seqf(T,out,a,'AND'); P=len(c)
    dens={s:round(sum(c[(s*j)%P] for j in range(P//s))/(P//s),3) for s in (1,2,4,8,16,3)}
    th=theta(c)/P if a<=10 else float('nan')
    print(k,a,round(th,3),dens,flush=True)
