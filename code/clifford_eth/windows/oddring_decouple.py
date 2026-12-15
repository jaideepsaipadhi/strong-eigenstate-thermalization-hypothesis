import numpy as np
exec(open('mech.py').read().split("# verify c(n)")[0].replace("  break\n",""))
# after loop M,v,m for trial 5
q=31
def evc(lp,z):
  r=0
  while lp:
    l=lp&-lp; e=l.bit_length()-1-O; r^=gp(z,e%31); lp^=l
  return r
def mm2(X,Y): return [[gm(X[i][0],Y[0][j])^gm(X[i][1],Y[1][j]) for j in range(2)] for i in range(2)]
def ordm(A):
  X=[[1,0],[0,1]]
  for k in range(1,2000):
    X=mm2(X,A)
    if X==[[1,0],[0,1]]: return k
inv=lambda a: gp(a,1022)
comp=[]
for c in range(31):
  z=gp(zeta,c); zm=gp(z,m%31); A=[[gm(inv(zm),evc(M[i][j],z)) for j in range(2)] for i in range(2)]
  o=ordm(A); kind='split' if 31%o==0 and o!=3 and o!=1 else ('ns' if 33%o==0 else '?')
  if o==1: kind='split'
  vz=[evc(x,z) for x in v]; wz=[evc(x,gp(zeta,(31-c)%31)) for x in v]
  comp.append((c,z,zm,A,vz,wz,kind,o))
print('kinds',[(c[0],c[6],c[7]) for c in comp])
def gam(cp,t):
  c,z,zm,A,vz,wz,kind,o=cp; u=vz[:]
  X=[[1,0],[0,1]]
  for _ in range(t): X=mm2(X,A)
  u=[gm(X[0][0],vz[0])^gm(X[0][1],vz[1]),gm(X[1][0],vz[0])^gm(X[1][1],vz[1])]
  return gm(wz[0],u[1])^gm(wz[1],u[0])
ns=[cp for cp in comp if cp[6]=='ns']; sp=[cp for cp in comp if cp[6]=='split']
G={}
for cp in ns:
  for t in range(33): G[(cp[0],t)]=gam(cp,t)
N=np.zeros((33,31),int)
for t in range(33):
  for p in range(31):
    s=0
    for cp in ns: s^=gm(gp(cp[1],p),G[(cp[0],t)])
    assert s in (0,1); N[t,p]=s
S=np.zeros((31,31),int)
for t in range(31):
  for p in range(31):
    s=0
    for cp in sp: s^=gm(gp(cp[1],p),gam(cp,t))
    S[t,p]=s
# reconstruct c(n)
Mq=[[tor(M[i][j],q) for j in range(2)] for i in range(2)]; vq=[tor(x,q) for x in v]
w=vq[:]; seq=[0]
for n in range(1,1023):
  w=[cm(Mq[0][0],w[0],q)^cm(Mq[0][1],w[1],q),cm(Mq[1][0],w[0],q)^cm(Mq[1][1],w[1],q)]
  seq.append((cm(rev(vq[0],q),w[1],q)^cm(rev(vq[1],q),w[0],q))&1)
rec=[S[n%31,(m*n)%31]^N[n%33,(m*n)%31] for n in range(1023)]
print('reconstruction ok:',rec==seq)
a=1-2*np.array(seq); F=np.fft.fft(a); P=1023
Hs=1-2*N  # 33 x 31
best=[]
for k in range(1,P):
  k2=k%33
  H=np.array([np.sum(Hs[:,p]*np.exp(-2j*np.pi*k2*np.arange(33)/33)) for p in range(31)])
  bound=31*np.sum(np.abs(H)**2)
  best.append((abs(F[k])**2,bound))
best=np.array(best)
print('max |F|^2/P^2',best[:,0].max()/P**2,' max CS bound/P^2',best[:,1].max()/P**2,' median bound/P^2',np.median(best[:,1])/P**2)
