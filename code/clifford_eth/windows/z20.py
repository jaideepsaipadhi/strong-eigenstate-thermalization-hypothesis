exec(open('/tmp/cl/val33.py').read().split("import collections")[0])
ok=0;tot=0
for w,s0 in L:
  v=vecu('I'*s0+w);f=[];Z=[]
  for n in range(1,5):
    v=[ __import__('functools').reduce(lambda a,b:a^b,[cm(N[r][c],v[c]) for c in range(4)],0) for r in range(4)]
    k=(n-1)//2;Z.append((val(v)==k,[(x>>k)&1 for x in v]))
  if not all(z[0] for z in Z): continue
  tot+=1;A,B,C,D=[z[1] for z in Z]
  good=all(any(z) for z in (A,B,C,D)) and any(b^c^d for b,c,d in zip(B,C,D))
  ok+=good
  if not good: print('FAIL',w,s0)
print('c=-1 strings:',tot,'rescaled finite check passed:',ok)
