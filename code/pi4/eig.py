# max over momentum eigenstates of |<P_0 Q_1>| for all 2-site Paulis, KIM U = K exp(-i(pi/4 sum ZZ + h sum Z))
import numpy as np, sys, scipy.linalg as sla
I2=np.eye(2); X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1.,-1]).astype(complex)
def run(L,h):
    N=2**L; idx=np.arange(N); bits=(idx[:,None]>>(L-1-np.arange(L)))&1; z=1-2*bits
    ph=np.pi/4*(z*np.roll(z,-1,1)).sum(1)+h*z.sum(1)
    k1=np.cos(np.pi/4)*I2-1j*np.sin(np.pi/4)*X
    K=np.array([[1]],complex)
    for _ in range(L): K=np.kron(K,k1)
    U=K*np.exp(-1j*ph)[None,:]
    sh=((idx<<1)|(idx>>(L-1)))&(N-1)
    # momentum basis via orbit reps
    seen=np.zeros(N,bool); out={}
    Pk={}
    for q in range(L):
        cols=[]
        seen[:]=False
        for r in range(N):
            if seen[r]: continue
            orb=[r]; c=sh[r]
            while c!=r: orb.append(c); c=sh[c]
            seen[orb]=True; p=len(orb)
            if (q*p)%L: continue
            v=np.zeros(N,complex)
            for m,s in enumerate(orb): v[s]=np.exp(-2j*np.pi*q*m/L)
            cols.append(v/np.linalg.norm(v))
        Pk[q]=np.array(cols).T
    ops={a+b:np.kron(np.kron(A,B),np.eye(2**(L-2))) for a,A in zip('XYZ',(X,Y,Z)) for b,B in zip('XYZ',(X,Y,Z))}
    best={s:0 for s in ops}
    for q,V in Pk.items():
        Uk=V.conj().T@U@V
        w,E=np.linalg.eig(Uk)
        E,_=np.linalg.qr(E)  # orthonormalize (degenerate blocks)
        Psi=V@E
        for s,O in ops.items():
            ex=np.real(np.einsum('ij,ij->j',Psi.conj(),O@Psi))
            best[s]=max(best[s],np.abs(ex).max())
    return best
for L in [int(a) for a in sys.argv[2:]]:
    h=float(sys.argv[1]); b=run(L,h); top=sorted(b.items(),key=lambda x:-x[1])[:5]
    print(f'h={h:.4f} L={L} max|<PQ>| over eigenstates:',' '.join(f'{s}={v:.3f}' for s,v in top),flush=True)
