import numpy as np,itertools,sys
from scipy.linalg import expm
h=float(sys.argv[1]);L=8;c,s=np.cos(2*h),np.sin(2*h)
P={'I':np.eye(2,dtype=complex),'X':np.array([[0,1],[1,0]],complex),'Y':np.array([[0,-1j],[1j,0]]),'Z':np.diag([1.,-1]).astype(complex)}
ux=expm(-1j*np.pi/4*P['X']);idx=np.arange(2**L);bits=(idx[:,None]>>np.arange(L-1,-1,-1))&1;zs=1-2*bits
d=np.exp(-1j*(np.pi/4*(zs*np.roll(zs,-1,1)).sum(1)+h*zs.sum(1)))
def U(v):
    M=(d*v).reshape([2]*L)
    for j in range(L):M=np.moveaxis(np.tensordot(ux,np.moveaxis(M,j,0),axes=(1,0)),0,j)
    return M.reshape(-1)
def T(v):return v.reshape([2]*L).transpose([L-1]+list(range(L-1))).reshape(-1)
m=np.array([1,-1])/np.sqrt(2);Fd=expm(1j*h*P['Z']);Dd=expm(1j*np.pi/4*np.kron(P['Z'],P['Z']))
for a in (Dd@np.kron(m,Fd@m),Dd@np.kron(Fd@m,m)):
    v=np.array([1.+0j])
    for _ in range(L//2):v=np.kron(v,a)
    if abs(abs(np.vdot(v,U(U(v))))-1)<1e-9:break
comps=[v,T(v),U(v),T(U(v))]
def ex(w,st):
    M=w.reshape([2]*L)
    for j,p in enumerate(st):
        if p!='I':M=np.moveaxis(np.tensordot(P[p],np.moveaxis(M,j,0),axes=(1,0)),0,j)
    return np.vdot(w,M.reshape(-1)).real
E1={('Y','Z'):1,('Z','X'):s,('Z','Y'):c,('X','X'):c,('X','Y'):-s}      # dimer (first,second)
E2={(b,a):val for (a,b),val in E1.items()}                              # reflected dimer
def rule(st,E,par):
    val=1.0;st=list(st)+['I']*(L-len(st))
    for j in range(par,par+L,2):
        a,b=st[j%L],st[(j+1)%L]
        if a=='I' and b=='I':continue
        val*=E.get((a,b),0.0)
    return val
bad=0;nz=[];tot=0
for w in range(1,6):
    for st in itertools.product('IXYZ',repeat=w):
        if st[0]=='I' or st[-1]=='I':continue
        tot+=1;num=np.mean([ex(q,st) for q in comps])
        pred=0.25*(rule(st,E1,0)+rule(st,E1,1)+rule(st,E2,0)+rule(st,E2,1))
        alt=0.25*(rule(st,E1,0)+rule(st,E1,1)+rule(st,E2,1)+rule(st,E2,0))
        if abs(num-pred)>1e-9:bad+=1
        if abs(num)>1e-9:nz.append((''.join(st),round(num,4)))
print('h=%.2f strings of width<=5: %d ; rule mismatches: %d ; non-zero in omega_h: %d'%(h,tot,bad,len(nz)))
print(' width<=3 non-zero:',[x for x in nz if len(x[0])<=3]);print(' width 4 non-zero count',sum(len(x[0])==4 for x in nz),' width 5:',sum(len(x[0])==5 for x in nz))
