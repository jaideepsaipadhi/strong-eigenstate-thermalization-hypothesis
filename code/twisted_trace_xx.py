import numpy as np,sys
src=open('/tmp/e/chiral.py').read().split('w,V=np.linalg.eig')[0];exec(src)
c=(-1j)**L;ph=np.sqrt(1/c+0j);Vm=ph*U           # Sigma V Sigma = V^dagger
S1=(np.array([[0,-1j],[1j,0]])+np.diag([1.,-1]))/np.sqrt(2)
Sg=np.array([[1.]]); 
for j in range(L):Sg=np.kron(S1,Sg)           # site j <-> bit j (kron order: last factor = bit 0)
rev=np.zeros(D,int)
for j in range(L):rev|=((idx>>j)&1)<<(L-1-j)
Rp=np.zeros((D,D));Rp[rev,idx]=1                # j -> L-1-j
Sp=Rp@Sg
print('chiral check',np.abs(Sp@Vm@Sp.conj().T-Vm.conj().T).max(),' Tr Sigma\'=',np.round(np.trace(Sp),3))
def XX(a,b):
    P=np.zeros((D,D));P[idx^(1<<a)^(1<<b),idx]=1;return P
for name,A in (('X0 X_{L-1} (fold bond)',XX(0,L-1)),('X_{L/2-1} X_{L/2} (fold bond)',XX(L//2-1,L//2)),('X0 X1 (inside)',XX(0,1))):
    M=Sp@A;K=[];W=np.eye(D,dtype=complex);V2=(Vm@Vm).conj().T
    for t in range(41):
        K.append(np.trace(M@W).real/2**(L/2));W=W@V2
    print(name,'K(t), t=0..8:',np.round(K[:9],3),' Cesaro(0..40)=%.3f'%np.mean(K))
