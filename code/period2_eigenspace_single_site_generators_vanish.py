import numpy as np, functools as ft
X=np.array([[0,1],[1,0.]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex);I=np.eye(2)
def ex(a,G): 
    w,v=np.linalg.eigh(G); return (v*np.exp(-1j*a*w))@v.conj().T
def tot(L,P):
    N=2**L;S=np.zeros((N,N),complex)
    for j in range(L):
        S+=ft.reduce(np.kron,[P if i==j else I for i in range(L)])
    return S
def Dg(L):
    z=np.array([1,-1.]);d=np.zeros(2**L)
    idx=np.arange(2**L)
    bits=[(1-2*((idx>>(L-1-j))&1)) for j in range(L)]
    for j in range(L): d+=bits[j]*bits[(j+1)%L]
    return np.exp(-1j*np.pi/4*d)
def run(L,M,label):
    U=ft.reduce(np.kron,[M]*L)*Dg(L)[None,:]
    lam,V=np.linalg.eig(U@U)
    target=(-1j)**L
    w,v=np.linalg.eig(U)
    for sgn in [1,-1]:
        for l0 in [np.sqrt(target+0j)*sgn]:
            m=np.abs(w-l0)<1e-8
            if m.sum()==0: continue
            Q,_=np.linalg.qr(v[:,m])
            out=[np.linalg.norm(Q.conj().T@tot(L,P)@Q,2) for P in (X,Y,Z)]
            print(label,L,"eigval",np.round(l0,3),"dim",m.sum(),"||P Xtot P||,Y,Z =",np.round(out,10))
h=1.1
Msd=ex(np.pi/4,X)@ex(h,Z)
rng=np.random.default_rng(1)
A=rng.normal(size=3);A/=np.linalg.norm(A);Mr=ex(0.83,A[0]*X+A[1]*Y+A[2]*Z)
for L in [8,10]:
    run(L,Msd,"selfdual h=1.1"); run(L,Mr,"random gate")
