import numpy as np, sys
sys.path.insert(0,'/tmp')
exec(open('/tmp/d4.py').read().split('for h in [0.3,0.9]')[0])
I=np.eye(2);Y=np.array([[0,-1j],[1j,0]])
def op(d,L):
    r=1
    for j in range(L): r=np.kron(r,d.get(j%L,I))
    return r
L=8;P=np.eye(2**L)
for m in range(L//2):
    g=-op({2*m:X,(2*m+1)%L:X},L)
    K=-op({(2*m-2)%L:Z,(2*m-1)%L:Y,2*m:Z,2*m+1:Z,(2*m+2)%L:Y,(2*m+3)%L:Z},L)
    P=P@(np.eye(2**L)+g)/2@(np.eye(2**L)+K)/2
w,V=np.linalg.eigh((P+P.conj().T)/2); psi=V[:,-1]; print('rank',round(np.trace(P).real,6))
u=U(np.pi/4,L); q=u@u@psi
print('U2 overlap',abs(np.vdot(psi,q)))
print('<X0X1>',np.vdot(psi,op({0:X,1:X},L)@psi).real)
A=sum(op({j:X,(j+1)%L:X},L) for j in range(L))/L
up=u@psi
print('avgA psi',np.vdot(psi,A@psi).real,'Upsi',np.vdot(up,A@up).real)
