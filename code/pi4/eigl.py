# For each support length l, max over eigenstates and over Pauli strings on sites 0..l-1 (both ends non-identity) of |<P>|
import numpy as np, sys, itertools
I2=np.eye(2); Xm=np.array([[0,1],[1,0]],complex)
def eigvecs(L,h):
    N=2**L; idx=np.arange(N); bits=(idx[:,None]>>(L-1-np.arange(L)))&1; z=1-2*bits
    ph=np.pi/4*(z*np.roll(z,-1,1)).sum(1)+h*z.sum(1)
    k1=np.cos(np.pi/4)*I2-1j*np.sin(np.pi/4)*Xm; K=np.array([[1]],complex)
    for _ in range(L): K=np.kron(K,k1)
    U=K*np.exp(-1j*ph)[None,:]; sh=((idx<<1)|(idx>>(L-1)))&(N-1); out=[]
    for q in range(L):
        seen=np.zeros(N,bool); cols=[]
        for r in range(N):
            if seen[r]: continue
            orb=[r]; c=sh[r]
            while c!=r: orb.append(c); c=sh[c]
            seen[orb]=True; p=len(orb)
            if (q*p)%L: continue
            v=np.zeros(N,complex)
            for m,s in enumerate(orb): v[s]=np.exp(-2j*np.pi*q*m/L)
            cols.append(v/np.linalg.norm(v))
        V=np.array(cols).T; w,E=np.linalg.eig(V.conj().T@U@V); E,_=np.linalg.qr(E); out.append(V@E)
    return np.hstack(out), bits
def pauli_expect(Psi,bits,s,L):
    # P = prod_j s_j on site j; X flips bit, Z phase (-1)^bit, Y = i X Z
    N=Psi.shape[0]; idx=np.arange(N); flip=0; ph=np.ones(N,complex)
    for j,c in enumerate(s):
        b=bits[:,j]; m=1<<(L-1-j)
        if c in 'XY': flip|=m
        if c=='Z': ph*=(1-2*b)
        if c=='Y': ph*=1j*(1-2*b)
    # (P psi)[idx^flip] = ph[idx]*psi[idx]
    Ppsi=np.empty_like(Psi); Ppsi[idx^flip]=ph[:,None]*Psi
    return np.abs(np.real(np.einsum('ij,ij->j',Psi.conj(),Ppsi)))
h=float(sys.argv[1])
for L in [int(a) for a in sys.argv[2:]]:
    Psi,bits=eigvecs(L,h); res=[]
    for l in range(1,6):
        best=0;arg=''
        for s in itertools.product('IXYZ',repeat=l):
            if s[0]=='I' or s[-1]=='I': continue
            m=pauli_expect(Psi,bits,s,L).max()
            if m>best: best,arg=m,''.join(s)
        res.append(f'l={l}:{best:.3f}({arg})')
    print(f'h=pi/4+{h-np.pi/4:.2f} L={L}',' '.join(res),flush=True)
