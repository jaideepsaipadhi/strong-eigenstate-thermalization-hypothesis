# Fast injectivity test of Lambda_k: q -> U^dag Q U - Q (2-site TI, range<=k), ring L>=k+6.
# Functionals: all entries of the vectors (U^dag Q U - Q) b for a few random b.
import numpy as np, itertools, sys, time
if len(sys.argv)<3: sys.exit("Usage: python3 lcq_fast.py K L [NB]   (Paper A, Thm 3.34: K = 1..6, L >= K+6 even)")
from scipy.linalg import expm
k=int(sys.argv[1]); L=int(sys.argv[2]); nb=int(sys.argv[3]) if len(sys.argv)>3 else 2
n=2**L; rng=np.random.default_rng(5)
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
b,h,phi=np.arctan(3/5),np.arctan(3/4),1/3
idx=np.arange(n);sg=1-2*((idx[:,None]>>np.arange(L))&1)
def site(v,j,O):
    v=v.reshape(-1,2,2**j); return np.einsum('ab,xby->xay',O,v).reshape(v.shape[0]*2*2**j) if False else np.einsum('ab,xby->xay',O,v).reshape(-1)
def allsites(v,ops):
    for j,O in enumerate(ops): v=site(v,j,O)
    return v
dpar=lambda par: np.exp(-1j*np.pi/4*sum(sg[:,j]*sg[:,(j+1)%L] for j in range(par,L,2)))
De,Do=dpar(0),dpar(1)
k1=expm(-1j*b*X);F=expm(-1j*h*Z)
T=np.tan(np.pi/4-b);B=np.tan(h)*(1-T);x=(1j*B+np.sqrt(complex(4*T-B**2)))/2;y=-T/x
Hd=np.array([[1,1],[1,-1]])/np.sqrt(2);st=lambda r:(lambda v:v/np.linalg.norm(v))(Hd@np.array([r,1]))
u,w=st(x),st(y)
ax=lambda s: sum(np.vdot(s,P@s).real*P for P in (X,Y,Z)); rot=lambda A: expm(-1j*phi*A)
R1=[rot(ax(F@u)) if j%2==0 else rot(ax(F@w)) for j in range(L)]
c7=np.sqrt(7)/4; R2=[rot(-0.6*X-0.45*Y+(c7 if j%2==0 else -c7)*Z) for j in range(L)]
def U(v):
    v=allsites(v,[F]*L);v=De*v;v=allsites(v,R1);v=Do*v;v=allsites(v,[k1]*L)
    v=allsites(v,[F]*L);v=Do*v;v=allsites(v,R2);v=De*v;v=allsites(v,[k1]*L);return v
def Ud(v):
    c=lambda M: M.conj().T
    v=allsites(v,[c(k1)]*L);v=De.conj()*v;v=allsites(v,[c(R) for R in R2]);v=Do.conj()*v;v=allsites(v,[c(F)]*L)
    v=allsites(v,[c(k1)]*L);v=Do.conj()*v;v=allsites(v,[c(R) for R in R1]);v=De.conj()*v;v=allsites(v,[c(F)]*L);return v
t=rng.normal(size=n)+1j*rng.normal(size=n); print("unitarity check",np.linalg.norm(Ud(U(t))-t)/np.linalg.norm(t))
pc=[int(bin(i).count('1')&1) for i in range(1<<0)]
popsign=lambda m: 1-2*(np.bitwise_count(idx & m)&1) if hasattr(np,'bitwise_count') else 1-2*(np.array([bin(i&m).count('1')&1 for i in idx]))
def Qapply(v,off,lab):
    out=np.zeros(n,complex)
    for tt in range(L//2):
        xm=zm=0;ny=0
        for i,a in enumerate(lab):
            s=(off+2*tt+i)%L
            if a in (1,2): xm|=1<<s
            if a in (2,3): zm|=1<<s
            if a==2: ny+=1
        out[idx^xm]+= (1j**ny)*popsign(zm)*v
    return out
basis=[(off,lab) for m in range(1,k+1) for lab in itertools.product(range(4),repeat=m) if lab[0] and lab[-1] for off in (0,1)]
print("L",L,"k",k,"columns",len(basis),"functionals",nb*n)
bs=[rng.normal(size=n)+1j*rng.normal(size=n) for _ in range(nb)]; Ubs=[U(z) for z in bs]
t0=time.time()
M=np.empty((nb*n,len(basis)),complex); Bm=np.empty((nb*n,len(basis)),complex)
for c,(off,lab) in enumerate(basis):
    col=[];colb=[]
    for z,Uz in zip(bs,Ubs):
        Qz=Qapply(z,off,lab); col.append(Ud(Qapply(Uz,off,lab))-Qz); colb.append(Qz)
    M[:,c]=np.concatenate(col); Bm[:,c]=np.concatenate(colb)
print("built",round(time.time()-t0,1),"s")
for name,A in (("basis",Bm),("Lambda",M)):
    A=A/np.linalg.norm(A,axis=0); s=np.linalg.svd(A,compute_uv=False); e=s[::-1]**2; print(name,"min/max singular",np.sqrt(max(e[0],0)/e[-1]),"min",np.sqrt(max(e[0],0)))
print("total",round(time.time()-t0,1),"s")
