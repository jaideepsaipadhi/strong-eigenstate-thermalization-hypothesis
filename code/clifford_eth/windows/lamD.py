exec(open('/tmp/cl/lam2q.py').read().split("random.seed(5)")[0])
import random
random.seed(11)
for q in (32,64):
  st=ringops(q);n=4*q
  for Dl in (2*q,q,q//2,q//4):
    cols=[]
    for i in range(n):
      w=[0]*4;w[i//q]=1<<(i%q);m2=w
      for _ in range(Dl): m2=st(m2)
      x=[a^b for a,b in zip(w,m2)]
      cols.append(sum(((x[k]>>j)&1)<<(k*q+j) for k in range(4) for j in range(q)))
    piv={};ker=[]
    for i in range(n):
      a,b=cols[i],1<<i
      while a:
        h=a.bit_length()-1
        if h in piv: pa,pb=piv[h];a^=pa;b^=pb
        else: piv[h]=(a,b);break
      if a==0: ker.append(b)
    tov=lambda b:[(b>>(k*q))&((1<<q)-1) for k in range(4)]
    bad=0
    for tr in range(40):
      comb=0
      for kv in ker:
        if random.random()<0.5: comb^=kv
      x=tov(comb);mh=x
      for _ in range(Dl//2): mh=st(mh)
      bad+=frm(x,mh)
    print(q,'Delta',Dl,'dim fixed',len(ker),'lambda=1 on random fixed vectors:',bad,'/40',flush=True)
