exec(open('/tmp/cl/val.py').read().split("for word in ('IXXZXIX'")[0])
exec("L="+open('/tmp/cl/w7ring.py').read().split('L=')[1].split('\n')[0])
L=[('XIYYZY',1),('YXIYYZ',1),('XXZXIX',1)]+L
import collections
pat=collections.Counter()
for w,s0 in L:
  v=vecu('I'*s0+w);f=[]
  for n in range(0,80):
    f.append(val(v));v=[ __import__('functools').reduce(lambda a,b:a^b,[cm(N[r][c],v[c]) for c in range(4)],0) for r in range(4)]
  # fit f(n)=floor((n+c)/2) for n>=n0
  fits=[c for c in range(-6,7) if all(f[n]==(n+c)//2 for n in range(8,80))]
  pat[(tuple(fits),)]+=1
  print(w,s0,'f[0:10]',f[:10],'fit c:',fits)
print(pat)
