import numpy as np, itertools, sys
h=float(sys.argv[1]); n=int(sys.argv[2]); N=2**n
I2=np.eye(2); X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]]); Zm=np.diag([1.,-1]).astype(complex)
P={'I':I2,'X':X,'Y':Y,'Z':Zm}
def pm(s):
    O=np.array([[1.]],complex)
    for c in s: O=np.kron(O,P[c])
    return O
zd=np.array([[1-2*((s>>(n-1-k))&1) for k in range(n)] for s in range(N)])
E=np.pi/4*(zd[:,:-1]*zd[:,1:]).sum(1)+h*zd.sum(1)
K=np.array([[1]],complex); kick=(I2-1j*X)/np.sqrt(2)
for _ in range(n): K=np.kron(K,kick)
U=K@np.diag(np.exp(-1j*E)); Ud=U.conj().T
labels=[''.join(l) for l in itertools.product('IXYZ',repeat=n)][1:]
Bmat=np.array([pm(l).ravel() for l in labels])          # Pauli basis rows
def coords(O): return (Bmat.conj()@O.ravel())/N          # Pauli coefficients (traceless part)
gens=[]
for l in itertools.product('IXYZ',repeat=n-2):           # tau coboundaries, B on interior
    if all(c=='I' for c in l): continue
    Bo=pm('I'+''.join(l)+'I'); gens.append(coords(Ud@Bo@U-Bo))
for l in itertools.product('IXYZ',repeat=n-1):           # sigma coboundaries
    if all(c=='I' for c in l): continue
    s=''.join(l); gens.append(coords(pm('I'+s)-pm(s+'I')))
for r in range(n):                                       # ray zeros
    gens.append(coords(pm('I'*r+'X'+'I'*(n-1-r))))
for r in range(n-1):
    for c in 'ZY': gens.append(coords(pm('I'*r+c+c+'I'*(n-2-r))))
G=np.array(gens)
rk=np.linalg.matrix_rank(G,tol=1e-8); tot=len(labels)
print('h=%.3f window %d: traceless dim %d, rank of relations %d, quotient dim %d'%(h,n,tot,rk,tot-rk))
# which single strings are NOT in span? test projection residual for each basis string
Q,R=np.linalg.qr(G.T); Q=Q[:,np.abs(np.diag(R))>1e-8]
surv=[]
for i,l in enumerate(labels):
    e=np.zeros(tot,complex); e[i]=1; res=np.linalg.norm(e-Q@(Q.conj().T@e))
    if res>1e-6: surv.append(l)
print(' strings not forced to zero by linear relations (%d): %s'%(len(surv), surv[:40]))
