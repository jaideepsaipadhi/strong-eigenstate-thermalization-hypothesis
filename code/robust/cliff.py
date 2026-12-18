import numpy as np, itertools
N=64
def sh(a,k): return np.roll(a,k)
def Mv(x,z):  # Heisenberg image for h=0 KI
    nx=(x+z)%2; nz=(x*0 + (sh(x,1)+sh(x,-1)) + z+sh(z,1)+sh(z,-1))%2
    return nx,nz
def om(a,b): return int((a[0]@b[1]+a[1]@b[0])%2)
def orbit(v):
    o=[v];w=v
    while True:
        w=Mv(*w)
        if all((w[i]==v[i]).all() for i in (0,1)): return o
        o.append(w)
res=[]
for n in (1,2,3):
  for bits in itertools.product([0,1],repeat=2*n):
    if not any(bits) or (bits[0]==0 and bits[n]==0): continue
    x=np.zeros(N,int);z=np.zeros(N,int);x[:n]=bits[:n];z[:n]=bits[n:]
    o=orbit((x,z));Pd=len(o)
    for p in (1,2,4,8):
        if Pd%p: continue
        ok=all(om((sh(x,p*j),sh(z,p*j)),o[k])==0 for k in range(0,Pd,p) for j in range(N//p))
        if ok: res.append((p,n,bits,Pd)); break
res.sort(); print(len(res)); print(res[:8])
