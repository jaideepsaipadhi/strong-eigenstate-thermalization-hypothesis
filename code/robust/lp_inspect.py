import numpy as np, sys
from scipy.optimize import linprog
exec(open('probe_t.py').read().split('def run')[0])
t=set(eval(sys.argv[1])); g=eval(sys.argv[2]); K=int(sys.argv[3]); D=max(t)
tab,off=Stab(g,[],t,K)
pts=[(k,a) for k in range(1,K+1) for a in range(0,D*k+3) if tab[k][off+a]]   # a>=0 suffices (S symmetric in a)
NG=4*K; th=np.linspace(0,2*np.pi,NG,endpoint=False); T1,T2=np.meshgrid(th,th,indexing='ij'); T1=T1.ravel(); T2=T2.ravel()
# phi even in (k,a) and in a separately: weight w on orbit {(+-k,+-a)}
A=np.array([4*np.cos(k*T1)*np.cos(a*T2) if a>0 else 2*np.cos(k*T1) for k,a in pts]).T
c=np.array([4.0 if a>0 else 2.0 for k,a in pts])
r=linprog(-c,A_ub=-A,b_ub=np.ones(len(T1)),bounds=[(None,None)]*len(pts),method='highs')
w=r.x; print("mass",1+c@w)
o=np.argsort(-np.abs(w))
for i in o[:25]: print(pts[i], round(w[i],4))
