import numpy as np, itertools
X=np.array([[0,1],[1,0]]);Z=np.diag([1.,-1])
def U(h,L):
    k=np.cos(np.pi/4)*np.eye(2)-1j*np.sin(np.pi/4)*X
    F=np.diag(np.exp(-1j*h*np.array([1,-1])))
    K=1;Fa=1
    for j in range(L): K=np.kron(K,k);Fa=np.kron(Fa,F)
    zs=np.array([[1-2*((n>>(L-1-j))&1) for j in range(L)] for n in range(2**L)])
    e=sum(zs[:,j]*zs[:,(j+1)%L] for j in range(L))
    D=np.diag(np.exp(-1j*np.pi/4*e))
    return K@D@Fa
def mps(Kt,L):
    psi=np.zeros(2**L,complex)
    for bits in itertools.product([0,1],repeat=L):
        M=np.eye(Kt[0][0].shape[0])
        for d in range(L//2): M=M@Kt[bits[2*d]][bits[2*d+1]]
        psi[int(''.join(map(str,bits)),2)]=np.trace(M)
    return psi
for h in [0.3,0.9]:
    e=np.exp(1j*h);s2=np.sqrt(2)
    uR=e**-2*np.diag([e**4,e**-4,1,1])
    uL=e**-2*np.array([[np.cos(2*h),1j*np.sin(2*h),0,0],[1j*np.sin(2*h),np.cos(2*h),0,0],[0,0,e**2,0],[0,0,0,e**6]])
    Q=0.5*np.array([[1,-e**2,-1j*s2*np.sin(h)*e**3,s2*np.cos(h)*e**-3],[-1,-e**2,s2*np.cos(h)*e**3,-1j*s2*np.sin(h)*e**-3],[0,s2,1,e**-6],[s2,0,e**4,-e**-2]])
    Kt=[[0.5*(1j)**(a^b)*np.linalg.matrix_power(uL,a)@Q@np.linalg.matrix_power(uR,b) for b in (0,1)] for a in (0,1)]
    for L in (4,6,8):
        p=mps(Kt,L);u=U(h,L);q=u@u@p
        print(h,L,np.linalg.norm(p),np.linalg.norm(q-(-1)**(L//2)*p)/np.linalg.norm(p), abs(np.vdot(p,q))/np.vdot(p,p).real)
H=np.array([[1,1],[1,-1]])/np.sqrt(2)
for h in [0.7]:
    ez=lambda c: np.diag(np.exp(-1j*c*np.array([1,-1])))
    Kt=[[0.5*(1j)**(a^b)*np.linalg.matrix_power(ez(2*h),a)@H@np.linalg.matrix_power(ez(-2*h),b) for b in (0,1)] for a in (0,1)]
    for L in (4,8):
        p=mps(Kt,L);u=U(h,L);q=u@u@p
        print('d2',L,np.linalg.norm(q-(-1)**(L//2)*p)/np.linalg.norm(p))
