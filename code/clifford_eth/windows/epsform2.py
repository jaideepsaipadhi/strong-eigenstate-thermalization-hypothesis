exec(open('/tmp/cl/epsform.py').read().split("for w in (")[0].replace("exps={0}","exps=None").replace("""    mm=m;i=0
    while mm:
      if mm&1: exps={e+s*(1<<i) for e in exps for s in (1,-1)} if False else (lambda E,b:{x for x in [e+(1<<b) for e in E]+[e-(1<<b) for e in E]})(exps,i)
      mm>>=1;i+=1
""","""    from collections import Counter
    P=Counter({0:1});mm=m;i=0
    while mm:
      if mm&1:
        Q=Counter()
        for e,cn in P.items(): Q[e+(1<<i)]+=cn;Q[e-(1<<i)]+=cn
        P=Counter({e:c%2 for e,c in Q.items() if c%2})
      mm>>=1;i+=1
    exps=list(P)
"""))
import random,itertools
random.seed(3);res={}
for trial in range(150):
  k=random.randint(2,6);w=''.join(random.choice('XYZ') for _ in range(k))
  r=test(w,8)
  res[(r[1],r[2])]=res.get((r[1],r[2]),0)+1
  if r[1]!=r[2]: print('MISMATCH',w,r)
print('(direct eps, formula) counts on 16-site ring:',res)
