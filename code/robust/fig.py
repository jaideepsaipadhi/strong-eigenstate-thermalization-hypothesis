import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from ring import *
L=10;n=2**L;idx=np.arange(n);bits=(idx[:,None]>>np.arange(L))&1
sh=(np.roll(bits,1,axis=1)*(1<<np.arange(L))).sum(1); S=np.eye(n)[sh]
def bondavg(op2):
    tot=np.zeros((n,n),complex)
    for j in range(L):
        ops=[np.eye(2)]*L; ops[j]=op2[0]; ops[(j+1)%L]=op2[1]
        M=ops[L-1]
        for q in range(L-2,-1,-1): M=np.kron(M,ops[q])
        tot+=M
    return tot/L
fig,ax=plt.subplots(1,2,figsize=(9,3.4))
for a,(b,h,op,lab) in zip(ax,[(np.pi/4,0.37,(X,X),r'$\langle X_0X_1\rangle$'),(0.3,0.37,(Z,Z),r'$\langle Z_0Z_1\rangle$')]):
    u=U(L,np.pi/4,b,h); M=u+0.37*S+0.11*S@S
    w,E=np.linalg.eig(M); A=bondavg(op); o=np.argsort(w.real+1e3*np.round(w.imag,6)); w,E=w[o],E[:,o]
    cols=[];val=[];i=0
    while i<n:
        j=i
        while j+1<n and abs(w[j+1]-w[i])<1e-7: j+=1
        Q,_=np.linalg.qr(E[:,i:j+1]); ev,V=np.linalg.eigh(Q.conj().T@A@Q); cols.append(Q@V); val+=list(ev); i=j+1
    E=np.hstack(cols); val=np.array(val)
    q=np.angle(np.einsum('ij,ik,kj->j',E.conj(),u,E))
    a.scatter(q,val,s=3,c='#4a6fa5',lw=0)
    i=np.argmax(np.abs(val)); a.scatter([q[i]],[val[i]],s=30,facecolors='none',edgecolors='#c0392b')
    a.set_xlabel('quasienergy'); a.set_ylabel(lab); a.set_title(f'$J=\\pi/4$, $b={b:.2f}$, $h={h}$, $L={L}$',fontsize=9)
    print(b,np.sort(np.abs(val))[-5:])
plt.tight_layout(); plt.savefig('../../paper/scar_fig.pdf')
