import numpy as np, cvxpy as cp, sys
OFF=200
def lp(d):
    a=np.zeros(2*OFF+1,np.int64)
    for e in d: a[e+OFF]^=1
    return a
def mulp(a,b): return (np.convolve(a,b)%2)[OFF:OFF+2*OFF+1]
s1=lp([-1,0,1]); s=lp([-1,1])
def M(v): x,z=v; return ((x+z)%2,(mulp(s1,x)+mulp(s,z))%2)
def B(v,w): x,z=v;x2,z2=w; return (np.convolve(x,z2[::-1])+np.convolve(z,x2[::-1]))%2
vs={'Z':(lp([]),lp([0])),'X':(lp([0]),lp([])),'ZZ':(lp([]),lp([0,1])),'XZ':(lp([0]),lp([1]))}
v=vs[sys.argv[1]]; K=int(sys.argv[2]); A=int(sys.argv[3])
S={}; w=v
for k in range(0,K+1):
    g=B(v,w); S[k]=set((np.nonzero(g)[0]-2*OFF).tolist()); w=M(w)
pts=[(a,n) for n in range(K+1) for a in range(-A,A+1)]
N=len(pts); X=cp.Variable((N,N),symmetric=True); cons=[X>>0,cp.trace(X)==1]
E=0
for i,(a,n) in enumerate(pts):
    for j in range(i+1,N):
        b,m=pts[j]
        d,k=(b-a,m-n) if m>=n else (a-b,n-m)
        if d in S[k]: cons.append(X[i,j]==0); E+=1
val=cp.Problem(cp.Maximize(cp.sum(X)),cons).solve(solver='SCS',eps=1e-5)
print(sys.argv[1],f'box n<= {K}, |a|<= {A}: |F|={N} edges={E} theta={val:.3f} theta/|F|={val/N:.4f}',flush=True)
