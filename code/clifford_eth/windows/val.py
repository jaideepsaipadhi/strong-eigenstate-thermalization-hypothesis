import pickle
M=pickle.load(open('/tmp/cl/M.pkl','rb'))
K=160  # work mod u^K, u=y+1, polys as ints in u (bit i = u^i)
def cm(a,b):
  r=0
  while b:
    if b&1: r^=a
    a<<=1;b>>=1
  return r&((1<<K)-1)
def inv1pu():  # 1/(1+u) = sum u^i
  return (1<<K)-1
def ypow(e):
  if e>=0:
    r=1
    for _ in range(e): r=cm(r,0b11)
    return r
  r=1;iv=inv1pu()
  for _ in range(-e): r=cm(r,iv)
  return r
Mu=[[0]*4 for _ in range(4)]
for r in range(4):
  for c in range(4):
    for e in M[r][c]: Mu[r][c]^=ypow(e)
N=[[Mu[r][c]^(1 if r==c else 0) for c in range(4)] for r in range(4)]
P={'I':(0,0),'X':(1,0),'Y':(1,1),'Z':(0,1)}
def vecu(word):
  v=[0]*4
  for i,ch in enumerate(word):
    cell,q=divmod(i,2);x,z=P[ch];yy=ypow(cell)
    if x: v[q]^=yy
    if z: v[2+q]^=yy
  return v
def val(w):
  m=K
  for x in w:
    if x: m=min(m,(x&-x).bit_length()-1)
  return m
for word in ('IXXZXIX','IXIYYZY','XYZXY'):
  w=vecu(word);f=[]
  for n in range(0,120):
    f.append(val(w));w=[ __import__('functools').reduce(lambda a,b:a^b,[cm(N[r][c],w[c]) for c in range(4)],0) for r in range(4)]
  print(word,'f(n):',f[:40])
  print('   f(n)==floor((n-1)/2) for 1<=n<120:',all(f[n]==(n-1)//2 for n in range(1,120)))
def mm(A,B): return [[ __import__('functools').reduce(lambda a,b:a^b,[cm(A[r][k],B[k][c]) for k in range(4)],0) for c in range(4)] for r in range(4)]
low=lambda A:[[x&1 for x in row] for row in A]
N2=mm(N,N);N3=mm(N2,N)
print('N0=',low(N));print('N0^2=',low(N2));print('N^3 mod u =',low(N3))
# check N^3 = u * N * E  =>  test whether N^3/u - N*X solvable... simply check N^4 vs u*N^2
N4=mm(N3,N)
print('N^4 mod u:',low(N4))
D=[[ (N4[r][c]^cm(0b10,N2[r][c])) for c in range(4)] for r in range(4)]
print('valuation of N^4 - u N^2 entries:',[[ (x&-x).bit_length()-1 if x else 'inf' for x in row] for row in D])
w=vecu('IXXZXIX');Z=[]
for n in range(1,5):
  w=[ __import__('functools').reduce(lambda a,b:a^b,[cm(N[r][c],w[c]) for c in range(4)],0) for r in range(4)]
  k=(n-1)//2;Z.append([ (x>>k)&1 for x in w])
A,B,C,D=Z
print('z1..z4 mod u:',Z,' B+C+D mod u:',[b^c^d for b,c,d in zip(B,C,D)])
