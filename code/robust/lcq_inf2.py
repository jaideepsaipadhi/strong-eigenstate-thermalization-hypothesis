# No 2-site-TI local conserved quantity of support <= k for the certified circuit, on the infinite chain.
# Rank of q -> U^dag Q U - Q tested through random bilinear functionals on a ring of L0 >= k+8 sites.
import numpy as np, itertools, sys, time
if len(sys.argv)<2: sys.exit("Usage: python3 lcq_inf2.py K [L]   (Paper A, Thm 3.34: K = 1..6)")
from scipy.linalg import expm
k=int(sys.argv[1]); L=int(sys.argv[2]) if len(sys.argv)>2 else k+8+((k+8)%2); n=2**L; rng=np.random.default_rng(11)
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex);I2=np.eye(2,dtype=complex)
b,h,phi=np.arctan(3/5),np.arctan(3/4),1/3
idx=np.arange(n);sg=1-2*((idx[:,None]>>np.arange(L))&1)
def site(v,j,O):
    v=v.reshape(2**(L-1-j),2,2**j); return np.einsum('ab,xby->xay',O,v).reshape(-1)
def all_sites(v,ops):
    for j,O in enumerate(ops): v=site(v,j,O)
    return v
dpar=lambda par: np.exp(-1j*np.pi/4*sum(sg[:,j]*sg[:,(j+1)%L] for j in range(par,L,2)))
De,Do=dpar(0),dpar(1)
k1=expm(-1j*b*X);F=expm(-1j*h*Z)
T=np.tan(np.pi/4-b);B=np.tan(h)*(1-T);x=(1j*B+np.sqrt(complex(4*T-B**2)))/2;y=-T/x
Hd=np.array([[1,1],[1,-1]])/np.sqrt(2);st=lambda r:(lambda v:v/np.linalg.norm(v))(Hd@np.array([r,1]))
u,w=st(x),st(y)
axis=lambda s: sum(np.vdot(s,P@s).real*P for P in (X,Y,Z)); rot=lambda A: expm(-1j*phi*A)
R1=[rot(axis(F@u)) if j%2==0 else rot(axis(F@w)) for j in range(L)]
c7=np.sqrt(7)/4
R2=[rot(-0.6*X-0.45*Y+(c7 if j%2==0 else -c7)*Z) for j in range(L)]
def Uv(v):  # UU = K De R2 Do F K Do R1 De F
    v=all_sites(v,[F]*L); v=De*v; v=all_sites(v,R1); v=Do*v; v=all_sites(v,[k1]*L)
    v=all_sites(v,[F]*L); v=Do*v; v=all_sites(v,R2); v=De*v; v=all_sites(v,[k1]*L); return v
# check scar from deformQ convention at this L
Dm=expm(-1j*np.pi/4*np.kron(Z,Z)); A=Dm.conj().T@np.kron(w,u); psi=A
for _ in range(L//2-1): psi=np.kron(psi,A)
psi/=np.linalg.norm(psi); print("L",L,"scar check |<psi|U|psi>|",abs(np.vdot(psi,Uv(psi))))
P=[I2,X,Y,Z]
basis=[]
for m in range(1,k+1):
    for lab in itertools.product(range(4),repeat=m):
        if lab[0]==0 or lab[-1]==0: continue
        for off in (0,1): basis.append((off,lab))
print("basis",len(basis))
def Qv(v,off,lab):
    out=np.zeros(n,complex)
    for t in range(L//2):
        s=v
        for i,a in enumerate(lab):
            if a: s=site(s,(off+2*t+i)%L,P[a])
        out+=s
    return out
r=int(np.ceil(np.sqrt(1.3*len(basis))))+2
a=[(lambda z:z/np.linalg.norm(z))(rng.normal(size=n)+1j*rng.normal(size=n)) for _ in range(r)]
bb=[(lambda z:z/np.linalg.norm(z))(rng.normal(size=n)+1j*rng.normal(size=n)) for _ in range(r)]
Ua=[Uv(z) for z in a]; Ub=[Uv(z) for z in bb]
Amat=np.array([a_.conj() for a_ in a]); UAmat=np.array([z.conj() for z in Ua])
cols=[];bas=[]
t0=time.time()
for off,lab in basis:
    QUb=np.array([Qv(z,off,lab) for z in Ub]); Qb=np.array([Qv(z,off,lab) for z in bb])
    cols.append((UAmat@QUb.T - Amat@Qb.T).ravel())   # <Ua|Q|Ub> - <a|Q|b>
    bas.append((Amat@Qb.T).ravel())
Mx=np.array(cols).T; Bx=np.array(bas).T
sB=np.linalg.svd(Bx,compute_uv=False); s=np.linalg.svd(Mx,compute_uv=False)
print("basis independence: min sv",sB[-1]/sB[0]); print("conservation map: min/max sv",s[-1]/s[0],"min",s[-1],"time",round(time.time()-t0,1))
