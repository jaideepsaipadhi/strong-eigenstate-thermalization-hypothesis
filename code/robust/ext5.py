import numpy as np
from ring import *
from scipy.optimize import minimize
L=4;b,h=0.3,0.37;J=np.pi/4
u=U(L,J,b,h);u2=u@u;rng=np.random.default_rng(3)
f=lambda p: 1-abs(np.vdot(d:=dimer(p[:4]+1j*p[4:],L),u2@d))
r=min((minimize(f,rng.normal(size=8),method='BFGS') for _ in range(20)),key=lambda r:r.fun)
A=r.x[:4]+1j*r.x[4:];A/=np.linalg.norm(A);psi=dimer(A,L)
# shift by one site: build permutation
n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1
sh=(np.roll(bits,1,axis=1)*(1<<np.arange(L))).sum(1)
Sv=lambda v: v[sh]
phi=u@psi; ph2=Sv(phi)
# fit ph2 as dimer B
g=lambda p: 1-abs(np.vdot(dimer(p[:4]+1j*p[4:],L),ph2))
q=min((minimize(g,rng.normal(size=8),method='BFGS') for _ in range(20)),key=lambda r:r.fun)
print(r.fun,q.fun)
B=q.x[:4]+1j*q.x[4:];B/=np.linalg.norm(B)
Dm=expm(-1j*J*np.kron(Z,Z))
for nm,M in (("A",A),("B",B)): print(nm,np.round(np.linalg.svd((Dm@M).reshape(2,2),compute_uv=False),4),np.round(np.linalg.svd(M.reshape(2,2),compute_uv=False),4))
k=expm(-1j*b*X);F=expm(-1j*h*Z);Y_=np.array([[0,-1j],[1j,0]])
P_,s,Qh=np.linalg.svd((Dm@A).reshape(2,2)); hi=P_[:,0]; lo=Qh[0]  # A=hi(site2m+1) x lo(site2m)
C=lambda x: abs(x@np.kron(Y_,Y_)@x)/np.vdot(x,x).real
W=Dm@np.kron(k,k)@Dm
for nm,y in (("hi,lo",W@np.kron(F@hi,F@lo)),("lo,hi",W@np.kron(F@lo,F@hi))): print(nm,C(y))
Hd=np.array([[1,1],[1,-1]])/np.sqrt(2)
rat=lambda x:(Hd@x)[0]/(Hd@x)[1]
x,yv=rat(lo),rat(hi); mu=lambda r:(r*np.cos(h)-1j*np.sin(h))/(np.cos(h)-1j*r*np.sin(h))
print("x",x,"y",yv,"mu(x)",mu(x),"mu(y)",mu(yv),"prod",mu(x)*mu(yv),"T",np.tan(np.pi/4-b),-1/np.tan(np.pi/4-b),"mu2x",mu(mu(x)))
