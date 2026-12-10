import numpy as np,sys
from scipy.linalg import expm
from scipy.optimize import minimize
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex);Y=1j*X@Z
h,b,L=float(sys.argv[1]),float(sys.argv[2]),8;J=np.pi/4;D=2**L
idx=np.arange(D);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
d=np.exp(-1j*(J*(zs*np.roll(zs,-1,1)).sum(1)+h*zs.sum(1)));u=expm(-1j*b*X)
def U(v):
    M=(d*v).reshape([2]*L)
    for j in range(L):M=np.moveaxis(np.tensordot(u,np.moveaxis(M,j,0),axes=(1,0)),0,j)
    return M.reshape(-1)
def build(a):
    q=np.array([1.+0j])
    for m in range(L//2):q=np.kron(q,a)
    return q
def f(x):
    a=x[:4]+1j*x[4:];a/=np.linalg.norm(a);q=build(a);return -abs(np.vdot(q,U(U(q))))
rng=np.random.default_rng(3);sols=[]
for _ in range(14):
    r=minimize(f,rng.normal(size=8),method='BFGS',options={'gtol':1e-12})
    if -r.fun>1-1e-9:
        a=r.x[:4]+1j*r.x[4:];a/=np.linalg.norm(a);sols.append(a)
print('exact solutions found:',len(sols))
D2=expm(1j*J*np.kron(Z,Z))
seen=[]
for a in sols:
    for nm,g in (('a',a),('D2^-1 a',D2.conj().T@a),('D2 a',D2@a)):
        s=np.linalg.svd(g.reshape(2,2),compute_uv=False)
        if nm=='a':ent=s[1]
    Mx=g=None
    # try both dressings; report Bloch vectors of factors when product
    for nm,g in (('D2 a',D2@a),('D2^-1 a',D2.conj().T@a)):
        uu,s,vv=np.linalg.svd(g.reshape(2,2))
        if s[1]<1e-6:
            l=uu[:,0];r_=vv[0];bl=lambda w:np.round([np.real(np.vdot(w,P@w)) for P in (X,Y,Z)],4)
            key=tuple(np.r_[bl(l),bl(r_)])
            if key not in seen:
                seen.append(key);print(nm,'is a product; Bloch(left)=',bl(l),' Bloch(right)=',bl(r_),' schmidt2 of a=%.3f'%ent)
print('c=cos2h=%.4f s=sin2h=%.4f cos2b=%.4f sin2b=%.4f'%(np.cos(2*h),np.sin(2*h),np.cos(2*b),np.sin(2*b)))
