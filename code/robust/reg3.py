import numpy as np,sys
from scipy.linalg import expm
from ring import U, dimer
X=np.array([[0,1],[1,0]],complex);Z=np.diag([1.,-1]).astype(complex)
L=int(sys.argv[1]);b,h=0.7,0.6
n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1;sg=1-2*bits
H1=sum(sg[:,j]*sg[:,(j+1)%L] for j in range(L)).astype(float)
T=np.tan(np.pi/4-b);B=np.tan(h)*(1-T)
x=(1j*B+np.sqrt(complex(4*T-B**2)))/2;y=-T/x
Hd=np.array([[1,1],[1,-1]])/np.sqrt(2)
st=lambda r:(lambda v:v/np.linalg.norm(v))(Hd@np.array([r,1]))
Dm=expm(-1j*np.pi/4*np.kron(Z,Z))
psi=dimer(Dm.conj().T@np.kron(st(y),st(x)),L)
u0=U(L,np.pi/4,b,h);c=np.vdot(psi,u0@(u0@psi));lam=np.sqrt(c)
sh=(np.roll(bits,1,axis=1)*(1<<np.arange(L))).sum(1)
w,E=np.linalg.eig(u0)
for sgn in (1,-1):
    Pm=(psi+sgn*(u0@psi)/lam)/2
    for eps in (1,-1):
        v=(Pm+eps*Pm[sh])/2  # (1+eps S)/2 ; S acts as v -> v[sh] (some convention)
        nv=np.linalg.norm(v)
        if nv<1e-8: continue
        v/=nv
        ev=np.vdot(v,u0@v)
        Q,_=np.linalg.qr(E[:,np.abs(w-ev)<1e-7])
        Cv=Q@(Q.conj().T@(H1*v)); mu=np.vdot(v,Cv).real
        res=np.linalg.norm(Cv-mu*v)
        C=Q.conj().T@(H1[:,None]*Q); evs=np.linalg.eigvalsh((C+C.conj().T)/2)
        mult=(np.abs(evs-mu)<1e-6).sum()
        print(L,"U-eig",np.round(ev,3),"dimE",Q.shape[1],"mu",round(mu,4),"||Cv-mu v||",f"{res:.1e}","mult of mu in C",mult,flush=True)
