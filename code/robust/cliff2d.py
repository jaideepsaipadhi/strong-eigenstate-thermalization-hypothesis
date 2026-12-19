import numpy as np
N=16
def nb(a): return (np.roll(a,1,0)+np.roll(a,-1,0)+np.roll(a,1,1)+np.roll(a,-1,1))%2
def M(x,z): return ((x+z)%2,(nb(x)+z+nb(z))%2)
def om(a,b): return int((a[0]*b[1]+a[1]*b[0]).sum()%2)
x=np.zeros((N,N),int);z=np.zeros((N,N),int);z[0,0]=1
v=(x,z);orb=[v];w=v
while True:
    w=M(*w)
    if (w[0]==v[0]).all() and (w[1]==v[1]).all(): break
    orb.append(w)
P=len(orb);print("period",P)
for p in (1,2,4,8):
    if P%p: continue
    ok=all(om((np.roll(np.roll(v[0],a,0),b,1),np.roll(np.roll(v[1],a,0),b,1)),orb[k])==0
           for k in range(0,P,p) for a in range(0,N,p) for b in range(0,N,p))
    print("p",p,"isotropic",ok)
    if ok: break
