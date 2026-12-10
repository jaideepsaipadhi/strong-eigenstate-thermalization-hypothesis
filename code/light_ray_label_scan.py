import sys,time,itertools
from auto import run_all_width_induction
mode=sys.argv[1]
if mode=='n3':
    for ys in (-1,+1):
        t=time.time();cnt,surv=run_all_width_induction(3,None,ys)
        print('n=3 full, Y-clause at a%+d: stage counts %s  surviving orbits %d (branches %d)  %.0fs'%(ys,cnt,len(surv),sum(o for _,o in surv),time.time()-t),flush=True)
else:
    n=int(sys.argv[2]);ys=int(sys.argv[3]);ori=int(sys.argv[4])
    chs=[];meta=[]
    seen=set()
    for u in itertools.product((0,1),repeat=n):
        for v in itertools.product((0,1),repeat=n):
            # canonical under joint shifts handled crudely: skip if a rotation pair seen
            ch=0
            for b in range(n):
                for a in range(n):
                    i0=(a-b)%n if ori==0 else (a+b)%n; i1=(a+b)%n if ori==0 else (a-b)%n
                    ch|=(u[i0]<<(2*(n*b+a)))|(v[i1]<<(2*(n*b+a)+1))
            chs.append(ch);meta.append((u,v))
    t=time.time();res=run_all_width_induction(n,chs,ys)
    from collections import Counter
    print('n=%d light-ray-constant labels (%d cases), Y-clause a%+d, orientation %d: stage histogram %s  (%.0fs)'%(n,len(chs),ys,ori,dict(Counter(s for _,s in res)),time.time()-t))
    for (u,v),(_,s) in zip(meta,res):
        if s==0:print('   SURVIVOR  leg0 (0=L,1=R) =',''.join(map(str,u)),'  leg1 (0=R\',1=L\') =',''.join(map(str,v)))
