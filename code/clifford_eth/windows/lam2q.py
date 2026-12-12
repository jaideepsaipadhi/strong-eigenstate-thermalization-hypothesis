import sys,random
sys.argv=['x','four_layer_window5_circuit','1']
exec(open('/tmp/cl/gen_ss.py').read().split('T0=time.time()')[0])
def ringops(q):
  mask=(1<<q)-1;rot=lambda x,e: ((x<<(e%q))|(x>>(q-e%q)))&mask if e%q else x
  st=lambda w:[ __import__('functools').reduce(lambda a,b:a^b,[rot(w[c],e) for c in range(4) for e in M[r][c]],0) for r in range(4)]
  return st
def frm(a,b): return (bin(a[0]&b[2]).count('1')+bin(a[1]&b[3]).count('1')+bin(a[2]&b[0]).count('1')+bin(a[3]&b[1]).count('1'))&1
random.seed(5)
for q in (32,64,128):
  st=ringops(q);cnt=[0,0];kerdim=None
  for trial in range(40):
    w=[random.getrandbits(q) for _ in range(4)]
    m2=w
    for _ in range(2*q): m2=st(m2)
    x=[a^b for a,b in zip(w,m2)]           # (1+M^{2q}) w  in ker (M+1)^{2q}
    mq=x
    for _ in range(q): mq=st(mq)
    cnt[frm(x,mq)]+=1
  print(q,'cells: lambda_{2q} on random fixed vectors (0s,1s):',cnt,flush=True)
print('--- full kernel of (M+1)^{2q}:')
import numpy as np
for q in (16,32,64):
  st=ringops(q);n=4*q
  # build matrix of A=(M+1)^{2q} = 1+M^{2q} on basis vectors
  cols=[]
  for i in range(n):
    w=[0]*4;w[i//q]=1<<(i%q);m2=w
    for _ in range(2*q): m2=st(m2)
    x=[a^b for a,b in zip(w,m2)]
    cols.append(sum(((x[k]>>j)&1)<<(k*q+j) for k in range(4) for j in range(q)))
  # kernel of A via elimination on augmented ints
  rows=[(cols[i], 1<<i) for i in range(n)]
  piv={};ker=[]
  for a,b in rows:
    while a:
      h=a.bit_length()-1
      if h in piv: pa,pb=piv[h];a^=pa;b^=pb
      else: piv[h]=(a,b);break
    if a==0: ker.append(b)
  def tov(b): return [ (b>>(k*q))&((1<<q)-1) for k in range(4)]
  bad=0
  for trial in range(60):
    comb=0
    for kv in ker:
      if random.random()<0.5: comb^=kv
    x=tov(comb);mq=x
    for _ in range(q): mq=st(mq)
    bad+=frm(x,mq)
  print(q,'cells: dim ker',len(ker),'| random kernel vectors with lambda=1:',bad,'/60',flush=True)
print('--- F(1) = image of kernel mod u:')
for q in (16,32,64):
  st=ringops(q);n=4*q;cols=[]
  for i in range(n):
    w=[0]*4;w[i//q]=1<<(i%q);m2=w
    for _ in range(2*q): m2=st(m2)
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
  imgs=set()
  for kv in ker:
    imgs.add(tuple(bin((kv>>(k*q))&((1<<q)-1)).count('1')%2 for k in range(4)))
  B=[int(''.join(map(str,t)),2) for t in imgs];pv={};r=0
  for b in B:
    while b:
      h=b.bit_length()-1
      if h in pv: b^=pv[h]
      else: pv[h]=b;r+=1;break
  print(q,'F(1) spanned by',sorted(imgs),'dim',r,flush=True)
