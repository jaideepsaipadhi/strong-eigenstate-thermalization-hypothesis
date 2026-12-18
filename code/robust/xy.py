import numpy as np
from ring import *
Hd=np.array([[1,1],[1,-1]])/np.sqrt(2); Yp=np.array([[0,-1j],[1j,0]])
def st(r): v=Hd@np.array([r,1]); return v/np.linalg.norm(v)
L=8;n=2**L
def bondavg(a,b_):
    tot=0
    for j in range(L):
        ops=[np.eye(2)]*L; ops[j]=a; ops[(j+1)%L]=b_
        M=ops[L-1]
        for q in range(L-2,-1,-1): M=np.kron(M,ops[q])
        tot=tot+M
    return tot/L
A=bondavg(X,X)+bondavg(Yp,Yp); Dm=expm(-1j*np.pi/4*np.kron(Z,Z))
for b,h in [(0.3,1.4),(1.1,0.37),(1.1,1.0),(-0.6,0.9),(0.6,1.3),(2.0,0.5)]:
    T=np.tan(np.pi/4-b);B=np.tan(h)*(1-T)
    if 4*T>B**2: print("real case",b,h);continue
    x=(1j*B+np.sqrt(complex(4*T-B**2)))/2; y=-T/x
    psi=dimer(Dm.conj().T@np.kron(st(y),st(x)),L); u=U(L,np.pi/4,b,h); phi=u@psi
    val=(np.vdot(psi,A@psi)+np.vdot(phi,A@phi)).real/2
    d=((1+T)**2+4*T-B**2)/((1-T)**2+B**2)
    print(b,h,"U2 overlap",round(abs(np.vdot(psi,u@phi)),10),"avg",round(val,6),"d/2",round(d/2,6))
print("curve")
for T in (0.5,0.2,2.0,-6.5):
    B=np.sqrt((1+T)**2+4*T); b=np.pi/4-np.arctan(T); h=np.arctan(B/(1-T))
    x=(1j*B+np.sqrt(complex(4*T-B**2)))/2; y=-T/x
    psi=dimer(Dm.conj().T@np.kron(st(y),st(x)),L); u=U(L,np.pi/4,b,h); phi=u@psi
    for nm,Op in (("XX-YY",bondavg(X,X)-bondavg(Yp,Yp)),("XY+YX",bondavg(X,Yp)+bondavg(Yp,X)),("XX+YY",A)):
        print(T,nm,round((np.vdot(psi,Op@psi)+np.vdot(phi,Op@phi)).real/2,6))
