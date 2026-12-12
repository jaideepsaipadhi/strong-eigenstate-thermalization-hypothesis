import sys
src=open('/tmp/cl/ctspace2.py').read().split("for W in (4,6,8,10):")[0]
exec(src)
exec(open('/tmp/cl/ctspace2.py').read().split("def basis")[1].join(["def basis",""]).split("B=basis")[0]) if False else None
exec("def basis"+open('/tmp/cl/ctspace2.py').read().split("def basis")[1].split("B=basis")[0])
for W in (10,14,18):
  Bs_=basis(W,100)
  # subspace with R_0 = 0: combos of basis with R_0 cancel
  import itertools
  vecs=Bs_;n=len(vecs)
  good=[]
  for mask in range(1,1<<n):
    st=[set() for _ in range(4)]
    for i in range(n):
      if mask>>i&1:
        for k in range(4): st[k]^=set(vecs[i][k])
    if not st[0]: good.append(st)
  print('W',W,'sym CT-space dim',n,'| nonzero elems with R_0=0:',len(good),[ (D(tuple(map(frozenset,g)),0)==tuple(map(frozenset,g)), all(len(x)==0 for x in D(tuple(map(frozenset,g)),1))) for g in good][:8],flush=True)
