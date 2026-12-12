exec(open('/tmp/cl/val33.py').read().split("import collections")[0])
mv_=lambda v:[ __import__('functools').reduce(lambda a,b:a^b,[cm(N[r][c],v[c]) for c in range(4)],0) for r in range(4)]
for w,s0 in L:
  v=vecu('I'*s0+w);W=[v]
  for n in range(90): W.append(mv_(W[-1]))
  f=[val(x) for x in W]
  cs=[c for c in range(-1,8) if all(f[n]==(n+c)//2 for n in range(30,90))]
  if not cs or cs[0]==-1: continue
  c=cs[0]; n0=min(n for n in range(1,30) if all(f[m]==(m+c)//2 for m in range(n,90)))
  k=lambda n:(n+c)//2
  z={n:[(W[n][i]>>k(n))&1 for i in range(4)] for n in range(n0,n0+4)}
  # mod-u recurrence: coefficient of z_{n+3}: a3*u^{k(n+3)-k(n+4)} -> 1 iff k(n+4)-k(n+3)==1 ; z_{n+2}: a2/u ->1 ; z_{n+1}: a1 u^{k(n+1)-k(n+4)}: 1 iff diff==2 ; z_n: a0/u^2 ->0
  ok=True
  for n in range(n0,n0+40):
    a=z[n+2][:]
    if k(n+4)-k(n+3)==1: a=[x^y for x,y in zip(a,z[n+3])]
    if k(n+4)-k(n+1)==2: a=[x^y for x,y in zip(a,z[n+1])]
    z[n+4]=a
    if not any(a): ok=False
  ok=ok and all(any(z[n]) for n in range(n0,n0+4))
  print(w,s0,'c=',c,'law from n0=',n0,'rescaled check:',ok,'-> r = 2q -',c,'for 2q-c >= n0')
