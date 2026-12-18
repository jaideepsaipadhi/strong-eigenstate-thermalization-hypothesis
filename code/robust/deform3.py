import numpy as np,sys
from scipy.linalg import expm
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
L=int(sys.argv[1]);phi=float(sys.argv[2]);b,h=0.7,0.6
n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1;sg=1-2*bits
def layer(ops):
    M=ops[L-1]
    for q in range(L-2,-1,-1):M=np.kron(M,ops[q])
    return M
def Dpar(par): return np.diag(np.exp(-1j*np.pi/4*sum(sg[:,j]*sg[:,(j+1)%L] for j in range(par,L,2))))
k=expm(-1j*b*X);F=expm(-1j*h*Z);K=layer([k]*L);Fl=layer([F]*L);De=Dpar(0);Do=Dpar(1)
T=np.tan(np.pi/4-b);B=np.tan(h)*(1-T)
x=(1j*B+np.sqrt(complex(4*T-B**2)))/2;y=-T/x
Hd=np.array([[1,1],[1,-1]])/np.sqrt(2);st=lambda r:(lambda v:v/np.linalg.norm(v))(Hd@np.array([r,1]))
u,v=st(x),st(y)
def axis(w): return sum(np.vdot(w,P@w).real*P for P in (X,Y,Z))
def rot(w): return expm(-1j*phi*axis(w))
# step 1 (state Psi_e): F, D_even, R1 (axes of Fu on even, Fv on odd), D_odd, K
R1=layer([rot(F@u) if j%2==0 else rot(F@v) for j in range(L)])
U1=K@Do@R1@De@Fl
# image dimer after step1 on odd bonds: compute by applying U1 to Psi_e and reading off
Dm=expm(-1j*np.pi/4*np.kron(Z,Z))
A=Dm.conj().T@np.kron(v,u)
psi=A
for _ in range(L//2-1): psi=np.kron(psi,A)
psi/=np.linalg.norm(psi)
phi1=U1@psi
# odd-step state is product over odd bonds; extract its single-site factors after D_odd^dagger and F: a (odd site) , c (even site)
t=(Do.conj().T@ (K.conj().T@phi1))  # = R1 De Fl psi, product state
t=t.reshape([2]*L)  # axis order: site L-1 ... site 0
s0=np.moveaxis(t,[L-1,L-2],[0,1]).reshape(4,-1)[:,0]  # sites 0 and 1 (axis L-1 is site0, L-2 site1)
# simpler: compute step-2 rotation axes from the product state F-applied in step 2: need state before step-2 rotation = De_odd... do generically:
# step 2 (state Psi_o): F, D_odd, R2, D_even, K  -- after F and D_odd the state is product; get per-site states numerically
pre=Do@Fl@phi1
pre=pre.reshape([2]*L)
def site_state(T_,j):
    M=np.moveaxis(T_,L-1-j,0).reshape(2,-1); U_,S_,Vh=np.linalg.svd(M); return U_[:,0],S_[1]/S_[0]
ss=[site_state(pre,j) for j in range(L)]
print("product check (second singular ratio max)",max(r for _,r in ss))
R2=layer([rot(ss[j][0]) for j in range(L)])
U2=K@De@R2@Do@Fl
UU=U2@U1
ov=abs(np.vdot(psi,UU@psi));print("L",L,"phi",phi,"scar overlap |<psi|U2U1|psi>|",round(ov,12))
w=np.linalg.eigvals(UU);th=np.sort(np.angle(w));gaps=np.diff(th)
c=1;md=1
for g in gaps:
    c=c+1 if g<1e-8 else 1;md=max(md,c)
print("max degeneracy of two-step operator",md)
cval=np.vdot(psi,UU@psi)
mult=(np.abs(w-cval)<1e-8).sum();print("multiplicity of scar eigenvalue",mult)
# shift by 2 sites
sh=(np.roll(bits,2,axis=1)*(1<<np.arange(L))).sum(1);S2=np.eye(n)[sh]
# joint eigenvectors in scar eigenspace
Ev=np.linalg.svd(UU-cval*np.eye(n))[2][-mult:].conj().T
S2c=Ev.conj().T@S2@Ev;es,Ws=np.linalg.eig(S2c);print("shift-by-2 eigenvalues on scar eigenspace",np.round(es,4))
# witness: translation-avg ZZ over all bonds in eigvectors of scar eigenspace
zz=sum(sg[:,j]*sg[:,(j+1)%L] for j in range(L))/L
C=Ev.conj().T@(zz[:,None]*Ev);print("ZZ compression on scar eigenspace",np.round(np.linalg.eigvalsh((C+C.conj().T)/2),4))
# level stats in a generic momentum sector of S2: use random combination to split sectors then within sector of shift eigenvalue e^{2pi i k*2/L}
ws,Es=np.linalg.eig(UU+0.37*S2)
lam=np.diag(np.linalg.inv(Es)@S2@Es)
rs=[]
for kk in range(L//2):
    sel=np.abs(lam-np.exp(2j*np.pi*kk/(L//2)))<1e-6
    if kk in (0,) or sel.sum()<20: continue
    th=np.sort(np.angle(np.diag(np.linalg.inv(Es)@UU@Es)[sel]));d=np.diff(np.r_[th,th[0]+2*np.pi]);d=d[d>1e-9]
    rs.append((np.minimum(d[1:],d[:-1])/np.maximum(d[1:],d[:-1])).mean())
print("<r> over sectors",np.round(rs,3))
def bondavg(P,Q):
    tot=0
    for j in range(L):
        ops=[np.eye(2)]*L;ops[j]=P;ops[(j+1)%L]=Q;tot=tot+layer(ops)
    return tot/L
Ap=bondavg(X,X)+bondavg(Y,Y);Am=bondavg(X,X)-bondavg(Y,Y)
d=((1+T)**2+4*T-B**2)/((1-T)**2+B**2)
print("scar <XX+YY>",round(np.vdot(psi,Ap@psi).real,4),"d/2",round(d/2,4),"<XX-YY>",round(np.vdot(psi,Am@psi).real,4),"cos2h/2",round(np.cos(2*h)/2,4))
