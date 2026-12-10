import sys,itertools,numpy as np
hh=float(sys.argv[1]);S=int(sys.argv[2]);sys.argv=['x',str(hh),'1','1']
exec(open('excl.py').read().split('var={}')[0])
sites=list(range(-S,1));strs=[]
for st in itertools.product('IXYZ',repeat=S+1):
    k=tuple((j,p) for j,p in zip(sites,st) if p!='I')
    if k:strs.append(k)
ix={k:i for i,k in enumerate(strs)};M=np.zeros((len(strs),len(strs)),complex)
for k,i in ix.items():
    A=ev({k:1},tau1)                       # tau, then T^{-1}
    for kk,v in A.items():
        k2=tuple((j-1,p) for j,p in kk)
        if k2 in ix:M[ix[k2],i]+=v
ev_=np.linalg.eigvals(M);print('h=%.3f window [-%d,0]: dim %d, ||M||=%.4f, spectral radius %.4f, #|eig|>0.999: %d'%(hh,S,len(strs),np.linalg.norm(M,2),np.abs(ev_).max(),(np.abs(ev_)>0.999).sum()))
