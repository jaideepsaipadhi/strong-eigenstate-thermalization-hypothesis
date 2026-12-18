import numpy as np,sys
from scipy.linalg import expm, null_space
from ring import U, dimer
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex)
L=int(sys.argv[1]);b,h=0.6,0.6
n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1;sg=1-2*bits
zz=sum(sg[:,j]*sg[:,(j+1)%L] for j in range(L))/L
T=np.tan(np.pi/4-b);B=np.tan(h)*(1-T);c=(4*T-B**2)/(1+T)**2
x=(1j*B+np.sqrt(complex(4*T-B**2)))/2;y=-T/x
Hd=np.array([[1,1],[1,-1]])/np.sqrt(2)
st=lambda r:(lambda v:v/np.linalg.norm(v))(Hd@np.array([r,1]))
Dm=expm(-1j*np.pi/4*np.kron(Z,Z))
u0=U(L,np.pi/4,b,h)
best=0
for (p,q) in ((x,y),(y,x)):
  psi=dimer(Dm.conj().T@np.kron(st(q),st(p)),L)
  cc=np.vdot(psi,u0@(u0@psi));lam=np.sqrt(cc)
  if abs(abs(cc)-1)>1e-8: print("not eigen",abs(cc));continue
  sh=(np.roll(bits,1,axis=1)*(1<<np.arange(L))).sum(1)
  for sgn in (1,-1):
    Pm=(psi+sgn*(u0@psi)/lam)/2
    for eps in (1,-1):
        v=(Pm+eps*Pm[sh])/2;nv=np.linalg.norm(v)
        if nv<1e-9: continue
        v/=nv; ev=np.vdot(v,u0@v)
        ok=np.linalg.norm(u0@v-ev*v)
        val=np.vdot(v,zz*v).real
        Q=null_space(u0-ev*np.eye(n),rcond=1e-9)
        C=Q.conj().T@(zz[:,None]*Q);e=np.linalg.eigvalsh((C+C.conj().T)/2)
        print(L,"eig resid",f"{ok:.1e}","<ZZ>",round(val,4),"dimE",Q.shape[1],"compression min",round(e.min(),4),"bound -c",round(-c,4),flush=True)
