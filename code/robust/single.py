import numpy as np,sys
from scipy.stats import unitary_group
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
def run(L,V):
    n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1
    cz=np.ones(n)
    for j in range(L): cz*=np.where(bits[:,j]&bits[:,(j+1)%L],-1,1)
    K=V
    for _ in range(L-1):K=np.kron(K,V)
    U=K*cz[None,:]
    sh=(np.roll(bits,1,axis=1)*(1<<np.arange(L))).sum(1); S=np.eye(n)[sh]
    w,E=np.linalg.eig(U+0.31*S+0.07*S@S)
    o=np.argsort(w.real+1e3*np.round(w.imag,7));w,E=w[o],E[:,o]
    res={}
    for nm,P in (("X",X),("Y",Y),("Z",Z)):
        d=np.zeros(n,complex)
        # translation-avg single-site op is diagonal? no: build sum
        A=0
        for j in range(L):
            ops=[np.eye(2)]*L;ops[j]=P;M=ops[L-1]
            for q in range(L-2,-1,-1):M=np.kron(M,ops[q])
            A=A+M
        A/=L; mx=0;i=0
        while i<n:
            j=i
            while j+1<n and abs(w[j+1]-w[i])<1e-7:j+=1
            Q,_=np.linalg.qr(E[:,i:j+1]);ev=np.linalg.eigvalsh(Q.conj().T@A@Q);mx=max(mx,abs(ev).max());i=j+1
        res[nm]=round(mx,3)
    return res
for seed in (4,5):
    V=unitary_group.rvs(2,random_state=seed)
    for L in (6,8,10):
        print("V",seed,"L",L,run(L,V),flush=True)
