import random
exec(open('c41.py').read().split('random.seed'+'(2)')[0])
# GF(2^10)
IRR=(1<<10)|(1<<3)|1
def gm(a,b):
  r=0
  while b:
    if b&1: r^=a
    b>>=1; a<<=1
    if a>>10&1: a^=IRR
  return r
def gp(a,e):
  r=1
  while e:
    if e&1: r=gm(r,a)
    a=gm(a,a); e>>=1
  return r
g=2  # check primitive
order=lambda a: next(d for d in sorted(set(x for k in range(1,1024) if 1023%k==0 for x in [k])) if gp(a,d)==1)
assert order(g)==1023
zeta=gp(g,33)
def ev(lp):  # laurent int (offset O) at zeta
  r=0
  while lp:
    l=lp&-lp; e=l.bit_length()-1-O; r^=gp(zeta,e%31); lp^=l
  return r
dlog={gp(g,i):i for i in range(1023)}
random.seed(7)
for trial in range(400):
  M=rnd(); m=random.choice([-1,1,2])
  M=[[mul(sh(m),M[i][j]) for j in range(2)] for i in range(2)]
  v=[[1<<O,0],[1<<O,(1<<O)|(1<<(O+1))]][trial%2]
  if trial!=5: continue
  print('m',m)
  for c in (0,1,3,5,7,11,15):
    z=gp(zeta,c)
    def evz(lp):
      r=0
      while lp:
        l=lp&-lp; e=l.bit_length()-1-O; r^=gp(z,e%31); lp^=l
      return r
    A=[[evz(M[i][j]) for j in range(2)] for i in range(2)]
    tau=A[0][0]^A[1][1]
    roots=[l for l in range(1,1024) if gm(l,l)^gm(tau,l)^1==0]
    print('coset',c,'tau',tau,'eigs in F1024:',[(r,dlog[r],order(r)) for r in roots])
  break
# verify c(n) = sum_zeta B_n(zeta)
q=31
Mq=[[tor(M[i][j],q) for j in range(2)] for i in range(2)]; vq=[tor(x,q) for x in v]
w=vq[:]; seq=[0]
for n in range(1,40):
  w=[cm(Mq[0][0],w[0],q)^cm(Mq[0][1],w[1],q),cm(Mq[1][0],w[0],q)^cm(Mq[1][1],w[1],q)]
  seq.append((cm(rev(vq[0],q),w[1],q)^cm(rev(vq[1],q),w[0],q))&1)
def evc(lp,z):
  r=0
  while lp:
    l=lp&-lp; e=l.bit_length()-1-O; r^=gp(z,e%31); lp^=l
  return r
def evr(x,z):  # ring poly bits -> value
  r=0
  for i in range(31):
    if x>>i&1: r^=gp(z,i)
  return r
pred=[]
for n in range(40):
  tot=0
  for c in range(31):
    z=gp(zeta,c); zi=gp(zeta,(31-c)%31)
    A=[[evc(M[i][j],z) for j in range(2)] for i in range(2)]
    vz=[evc(x,z) for x in v]; vzi=[evc(x,zi) for x in v]
    u=vz[:]
    for _ in range(n): u=[gm(A[0][0],u[0])^gm(A[0][1],u[1]),gm(A[1][0],u[0])^gm(A[1][1],u[1])]
    tot^=gm(vzi[0],u[1])^gm(vzi[1],u[0])
  pred.append(tot)
print('direct',seq[:40]); print('formula',pred)
w=vq[:]; s2=[0]
for n in range(1,1023):
  w=[cm(Mq[0][0],w[0],q)^cm(Mq[0][1],w[1],q),cm(Mq[1][0],w[0],q)^cm(Mq[1][1],w[1],q)]
  s2.append((cm(rev(vq[0],q),w[1],q)^cm(rev(vq[1],q),w[0],q))&1)
L=1023;bad=0
for n in range(L):
  if s2[n]^s2[(n+31)%L]^s2[(n+33)%L]^s2[(n+64)%L]: bad+=1
print('sep violations',bad, 'period check', s2[:5])
def mm2(X,Y): return [[gm(X[i][0],Y[0][j])^gm(X[i][1],Y[1][j]) for j in range(2)] for i in range(2)]
for c in (0,1,3,5,7,11,15):
  z=gp(zeta,c); A=[[evc(M[i][j],z) for j in range(2)] for i in range(2)]
  X=[[1,0],[0,1]]; o=None
  for k in range(1,1100):
    X=mm2(X,A)
    if X==[[1,0],[0,1]]: o=k;break
  print('coset',c,'order of M(zeta)',o,'det',gm(A[0][0],A[1][1])^gm(A[0][1],A[1][0]))
