import numpy as np, sys
from scipy.optimize import linprog
exec(open('probe_t.py').read().split('def run')[0])
t=set(eval(sys.argv[1])); g=eval(sys.argv[2]); D=max(t)
for K in [int(x) for x in sys.argv[3].split(',')]:
    tab,off=Stab(g,[],t,K)
    pts=[(k,a) for k in range(1,K+1) for a in range(0,D*k+3) if tab[k][off+a]]
    n1=3*K; n2=3*(D*K+3)
    th1=np.linspace(0,np.pi,n1); th2=np.linspace(0,np.pi,n2)
    T1,T2=np.meshgrid(th1,th2,indexing='ij'); T1=T1.ravel(); T2=T2.ravel()
    A=np.array([4*np.cos(k*T1)*np.cos(a*T2) if a>0 else 2*np.cos(k*T1) for k,a in pts]).T
    c=np.array([4.0 if a>0 else 2.0 for k,a in pts])
    r=linprog(-c,A_ub=-A,b_ub=np.ones(len(T1)),bounds=[(None,None)]*len(pts),method='highs')
    w=r.x; m=1+c@w
    # true min of phi_hat on a much finer random sample
    rs=np.random.default_rng(0).uniform(0,np.pi,(20000,2))
    ph=1+sum((4*np.cos(k*rs[:,0])*np.cos(a*rs[:,1]) if a>0 else 2*np.cos(k*rs[:,0]))*wi for (k,a),wi in zip(pts,w))
    print(f"K={K}: LP mass {m:.2f}; min phi_hat off-grid {ph.min():.3f}  => safe mass {m/(1-min(0,ph.min())) if ph.min()>-1 else float('nan'):.2f}",flush=True)
