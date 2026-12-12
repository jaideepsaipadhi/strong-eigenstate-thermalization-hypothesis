exec(open('/tmp/cl/lam2q.py').read().split("random.seed(5)")[0])
P_={'I':(0,0),'X':(1,0),'Y':(1,1),'Z':(0,1)}
for word,s0 in (('XXZXIX',1),('XYZXY',0)):
  for q in (16,32):
    st=ringops(q);v=[0]*4
    for i,ch in enumerate(word):
      cell,qq=divmod(s0+i,2);x,z=P_[ch]
      if x: v[qq]^=1<<cell
      if z: v[2+qq]^=1<<cell
    # w_i = N^i v, N = M+1
    W=[v]
    for i in range(1,4*q+1): W.append([a^b for a,b in zip(st(W[-1]),W[-1])])
    r=next(i for i in range(len(W)) if not any(W[i]))
    orb=[v]
    for t in range(1,4*q): orb.append(st(orb[-1]))
    ok=True
    for t in range(4*q):
      acc=[0]*4
      for i in range(min(t,r-1)+1):
        if (i & t)==i: acc=[a^b for a,b in zip(acc,W[i])]
      ok&= acc==orb[t]
    print(word,s0,'q',q,'rank r',r,'| orbit = sum over bit-submasks i of N^i v (Lucas):',ok)
