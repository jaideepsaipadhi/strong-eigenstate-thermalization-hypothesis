# KIM at h=pi/4 (Clifford). For each Pauli string P (range<=3): S_P = {(k,a): {P, T^a tau^k P}=0}; Delsarte LP mass in windows R.
import numpy as np, itertools, sys
from scipy.optimize import linprog
Rs=[int(x) for x in sys.argv[1].split(',')]; G=int(sys.argv[2])
Rmax=max(Rs); W=2*Rmax+8; off=W
def polymul(a,b): return np.convolve(a,b)%2
t=np.zeros(2*W+1,np.int64); t[off-1:off+2]=1
def mulM(x,z):  # (x,z) -> (x+z, t x + (t+1) z)
    tx=np.convolve(x,[1,1,1])[1:-1]%2; tz=np.convolve(z,[1,1,1])[1:-1]%2
    return (x+z)%2, (tx+tz+z)%2
def vec(s):
    x=np.zeros(2*W+1,np.int64); z=np.zeros(2*W+1,np.int64)
    for i,p in enumerate(s):
        if p in (1,2): x[off+i]=1
        if p in (2,3): z[off+i]=1
    return x,z
def Sset(s):
    v=vec(s); w=v; S=set()
    for k in range(0,Rmax+1):
        if k>0: w=mulM(*w)
        for a in range(-k-3,k+4):
            if k==0 and a<=0: continue
            # symplectic: sum_j v_x(j) w_z(j+a)... with w shifted by a
            sx=np.roll(w[0],a); sz=np.roll(w[1],a)
            if (v[0]@sz+v[1]@sx)%2: S.add((k,a))
    return S
def lp(S,R):
    pts=[g for g in S if g[0]<=R]
    th=np.linspace(0,2*np.pi,G,endpoint=False); T1,T2=np.meshgrid(th,th,indexing='ij'); T1=T1.ravel();T2=T2.ravel()
    A=np.array([2*np.cos(k*T1+a*T2) for k,a in pts]).T
    r=linprog(-2*np.ones(len(pts)),A_ub=-A,b_ub=np.ones(len(T1)),bounds=[(None,None)]*len(pts),method='highs')
    return 1-r.fun
for L in (1,2,3):
    for s in itertools.product(range(4),repeat=L):
        if s[0]==0 or s[-1]==0: continue
        S=Sset(s); name="".join("IXYZ"[p] for p in s)
        print(name, " ".join(f"R{R}:{lp(S,R):6.2f}" for R in Rs),flush=True)
