import sys
import os;sys.argv=['x',os.environ.get('CIRC'),'1']
exec(open('/tmp/cl/gen_ss.py').read().split('T0=time.time()')[0])
Mg=M
exec(open('/tmp/cl/val.py').read().split("P={'I'")[0].replace("M=pickle.load(open('/tmp/cl/M.pkl','rb'))","M=Mg"))
def val(w):
  m=K
  for x in w:
    if x: m=min(m,(x&-x).bit_length()-1)
  return m
mv_=lambda v:[ __import__('functools').reduce(lambda a,b:a^b,[cm(N[r][c],v[c]) for c in range(4)],0) for r in range(4)]
for k,name in enumerate(['X0','X1','Z0','Z1']):
  w=[0]*4;w[k]=1;W=[w]
  for n in range(130): W.append(mv_(W[-1]))
  fv=[val(x) for x in W]
  cs=[c for c in range(-4,8) if all(fv[n]>=(n+c)//2 for n in range(1,130))]
  ex=[c for c in range(-4,8) if all(fv[n]==(n+c)//2 for n in range(8,130))]
  # leading vector mod u at even large n
  n0=128;lead=tuple((x>>fv[n0])&1 for x in W[n0])
  print(name,'f[0:12]',fv[:12],'lower c',max(cs) if cs else None,'exact c (n>=8)',ex,'lead vec at n=128',lead)
def f(st):
  s=ext(st,4);return tuple(len(x)%2 for x in s)
for s0,w in ((0,'Y'),(1,'Y')):
  x=Bs(vec(s0,w));seen=[]
  while x not in seen: seen.append(x);x=D(x,0)
  i=seen.index(x);print('single-site',w,'qubit',s0,'c_ring(q) on D0 cycle any nonzero:',any(f(st)[1] for st in seen[i:]))
def ringops(q):
  mask=(1<<q)-1;rot=lambda x,e: ((x<<(e%q))|(x>>(q-e%q)))&mask if e%q else x
  return lambda w:[ __import__('functools').reduce(lambda a,b:a^b,[rot(w[c],e) for c in range(4) for e in Mg[r][c]],0) for r in range(4)]
for q in (16,32,64):
  st=ringops(q);img=set()
  for i in range(4*q):
    w=[0]*4;w[i//q]=1<<(i%q);m2=w
    for _ in range(2*q): m2=st(m2)
    img.add(tuple(a^b for a,b in zip(w,m2)))
  img.discard((0,0,0,0))
  print(q,'im(1+M^{2q}) nonzero elems',len(img),'TI:',all(all(c in (0,(1<<q)-1) for c in x) for x in img),[tuple(c&1 for c in x) for x in img])
