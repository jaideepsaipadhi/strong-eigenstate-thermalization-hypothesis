# 1-D restriction: points n*(q,r); S_line={n>0: [y^{n r}] p_{n q} = 1}; Delsarte LP on Z.
import numpy as np, sys
from scipy.optimize import linprog
q,r,R=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
K=q*R; off=K
prev=np.zeros(2*K+1,np.uint8); cur=np.zeros(2*K+1,np.uint8); cur[off]=1
coef={1:cur[off+r] if q==1 else None}
seq=np.zeros(K+1,np.uint8); seq_k={}
ks={n*q:n*r for n in range(1,R+1)}
out={}
for k in range(1,K+1):
    if k in ks: out[k//q]=cur[off+ks[k]]
    nxt=(np.convolve(cur,np.ones(3,np.uint8))[1:-1]+prev)%2; prev,cur=cur,nxt
S=[n for n in range(1,R+1) if out[n]]
G=8*R; th=np.linspace(0,np.pi,G)
A=np.array([2*np.cos(n*th) for n in S]).T
res=linprog(-2*np.ones(len(S)),A_ub=-A,b_ub=np.ones(G),bounds=[(None,None)]*len(S),method='highs')
tot=1-res.fun
print(f"line ({q},{r}) R={R}: density of S {len(S)/R:.3f}, LP sum phi = {tot:.3f} -> |omega| <= {1/np.sqrt(tot):.4f}",flush=True)
