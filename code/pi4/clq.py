# pi/4 Clifford point: anticommutation structure on the Z^2-orbit {T^a tau^n v}
import numpy as np, sys
from numpy.polynomial import polynomial as P
OFF=400
def lp(d):  # dict exponent->1  -> array with offset
    a=np.zeros(2*OFF+1,np.int64)
    for e in d: a[e+OFF]^=1
    return a
def mulp(a,b):  # Laurent product mod 2 (centered)
    c=np.convolve(a,b)%2; return c[OFF:OFF+2*OFF+1]
s1=lp([-1,0,1]); s=lp([-1,1])
def M(v):
    x,z=v; return ((x+z)%2,(mulp(s1,x)+mulp(s,z))%2)
def B(v,w):  # coeff d of result = commutation parity of v with T^d w
    x,z=v; x2,z2=w
    return (np.convolve(x,z2[::-1])+np.convolve(z,x2[::-1]))%2  # index shift: center at 2*OFF
v0={'Z':(lp([]),lp([0])),'X':(lp([0]),lp([])),'Y':(lp([0]),lp([0]))}[sys.argv[1]]
K=int(sys.argv[2])
orb=[v0]
for k in range(K): orb.append(M(orb[-1]))
S={}
for k in range(1,K+1):
    g=B(v0,orb[k]); S[k]=set((np.nonzero(g)[0]-2*OFF).tolist())
g0=B(v0,v0);S[0]=set((np.nonzero(g0)[0]-2*OFF).tolist())
print('|supp g_k|',[len(S[k]) for k in range(0,min(K+1,12))])
def anti(p,q):
    (a,n),(b,m)=p,q
    if m<n: (a,n),(b,m)=(b,m),(a,n)
    return (b-a) in S[m-n]   # v vs T^{b-a} tau^{m-n} v
# greedy clique, one point per layer n
cl=[(0,0)]
for n in range(1,K+1):
    for a in sorted(range(-2*n-3,2*n+4),key=abs):
        if all(anti(p,(a,n)) for p in cl): cl.append((a,n)); break
print('greedy clique size',len(cl),cl[:12])
