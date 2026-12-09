import numpy as np,itertools,math,sys
src=open('/tmp/g/grid.py').read().split('s0=')[0]
def run(h,w):
    g={};exec(src.replace('h=1.1','h=%r'%h),g)
    Phi,op,mul=g['Phi'],g['op'],g['mul']
    sites=list(range(0,w));big=list(range(-2,w))
    keys=list(itertools.product('IXYZ',repeat=w))
    bkeys={k:i for i,k in enumerate(itertools.product('IXYZ',repeat=w+2))}
    M=np.zeros((4**(w+2),4**w),complex)
    for j,k in enumerate(keys):
        A={():1}
        for s,p in zip(sites,k):
            if p!='I':A=mul(A,op(s,p))
        B=Phi(A)
        for kk,v in B.items():
            d=dict(kk);full=tuple(d.get(s,'I') for s in big);M[bkeys[full],j]+=v
    # embedding of window into big: rows with I on sites -2,-1
    E=np.zeros((4**(w+2),4**w));
    for j,k in enumerate(keys):E[bkeys[('I','I')+k],j]=1
    V=np.eye(4**w)
    for it in range(4*w+4):
        # keep Q in span V with M Q in E(span V)
        A=np.hstack([M@V,-E@V]);_,sv,vh=np.linalg.svd(A);null=vh[np.sum(sv>1e-9):].conj().T
        Vn=V@null[:V.shape[1]]
        if Vn.shape[1]==V.shape[1]:break
        q,_=np.linalg.qr(Vn);V=q
    return V.shape[1]
for h in [math.pi/8,math.pi/4,3*math.pi/8,0.3,1.1,0.0]:
    print(round(h,4),[run(h,w) for w in (2,3,4)],flush=True)
