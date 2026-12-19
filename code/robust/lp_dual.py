import numpy as np, sys
from scipy.optimize import linprog
exec(open('probe_t.py').read().split('def run')[0])
t=set(eval(sys.argv[1])); g=eval(sys.argv[2]); K=int(sys.argv[3]); D=max(t)
tab,off=Stab(g,[],t,K)
pts=[(k,a) for k in range(1,K+1) for a in range(0,D*k+3) if tab[k][off+a]]
n1=3*K; n2=3*(D*K+3)
th1=np.linspace(0,np.pi,n1); th2=np.linspace(0,np.pi,n2)
T1,T2=np.meshgrid(th1,th2,indexing='ij'); T1=T1.ravel(); T2=T2.ravel()
A=np.array([4*np.cos(k*T1)*np.cos(a*T2) if a>0 else 2*np.cos(k*T1) for k,a in pts]).T
c=np.array([4.0 if a>0 else 2.0 for k,a in pts])
r=linprog(-c,A_ub=-A,b_ub=np.ones(len(T1)),bounds=[(None,None)]*len(pts),method='highs')
mu=-r.ineqlin.marginals   # dual measure on grid points (mass at theta)
tot=mu.sum(); print("LP mass",1+c@r.x,"dual total",tot)
o=np.argsort(-mu)[:15]
for i in o: print(f"theta=({T1[i]/np.pi:.3f}pi, {T2[i]/np.pi:.3f}pi)  weight {mu[i]/tot:.3f}")
