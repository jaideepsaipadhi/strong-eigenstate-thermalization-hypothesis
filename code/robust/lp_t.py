import numpy as np, sys
from scipy.optimize import linprog
exec(open('probe_t.py').read().split('def run')[0])
t=set(eval(sys.argv[1])); g=eval(sys.argv[2])
for K in [int(x) for x in sys.argv[3].split(',')]:
    tab,off=Stab(g,[],t,K); D=max(t)
    pts=[(k,a) for k in range(1,K+1) for a in range(-D*k-2,D*k+3) if tab[k][off+a]]
    pts+= [(0,a) for a in range(1,D*K) if False]
    NG=4*K; th=np.linspace(0,2*np.pi,NG,endpoint=False); T1,T2=np.meshgrid(th,th,indexing='ij'); T1=T1.ravel(); T2=T2.ravel()
    A=np.array([2*np.cos(k*T1+a*T2) for k,a in pts]).T
    r=linprog(-2*np.ones(len(pts)),A_ub=-A,b_ub=np.ones(len(T1)),bounds=[(None,None)]*len(pts),method='highs')
    print(f"K={K}: |S|={len(pts)} LP mass {1-r.fun:.2f}",flush=True)
