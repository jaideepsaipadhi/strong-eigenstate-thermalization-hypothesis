import gen_t as G, numpy as np, sys
from scipy.optimize import linprog
def Stab(gam,bet,t,K):
    C=G.Circuit(t); C.KT  # small table only; recompute large p here
    D=max(abs(e) for e in t); W=2*(K*D+4*K+10)+1; off=W//2
    tv=np.zeros(2*D+1,np.uint8)
    for e in t: tv[e+D]=1
    p=[np.zeros(W,np.uint8),np.zeros(W,np.uint8)]; p[1][off]=1
    for k in range(2,K+2): p.append((np.convolve(p[-1],tv)[D:D+W]+p[-2])%2)
    tab={}
    for k in range(1,K+1):
        v=np.zeros(W,np.uint8)
        for j in gam: v=(v+np.roll(p[k],j))%2
        for j in bet: v=(v+np.roll(p[k-1],j))%2
        tab[k]=v
    return tab,off
def run(gam,bet,t,K=40):
    tab,off=Stab(gam,bet,t,K)
    inS=lambda k,a: (k>0 and tab[k][off+a]) or (k<0 and tab[-k][off-a]) or (k==0 and False)
    subs=[(q,p) for q in range(1,9) for p in range(1,9) if all(not inS(k,a) for k in range(q,K+1,q) for a in range(-K*3,K*3+1,p))
          and all(not inS(0,a) for a in range(p,3*K,p))]
    pts=[(k,a) for k in range(1,K//2+1) for a in range(-2*k*max(abs(e) for e in t),2*k*max(abs(e) for e in t)+1) if inS(k,a)]
    th=np.linspace(0,2*np.pi,64,endpoint=False); T1,T2=np.meshgrid(th,th,indexing='ij'); T1=T1.ravel(); T2=T2.ravel()
    A=np.array([2*np.cos(k*T1+a*T2) for k,a in pts]).T
    r=linprog(-2*np.ones(len(pts)),A_ub=-A,b_ub=np.ones(len(T1)),bounds=[(None,None)]*len(pts),method='highs')
    return subs[:5], 1-r.fun
for t,g in [({-2,-1,1,2},[-1,1]),({-2,-1,0,1,2},[-1,1]),({-2,-1,0,1,2},[0]),({-1,0,1},[0])]:
    print(sorted(t),g, run(g,[],t))
