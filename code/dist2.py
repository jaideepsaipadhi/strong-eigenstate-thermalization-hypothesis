import numpy as np, sys
exec(open('dist.py').read().split("for P,name in")[0])
Cs=[iter_(C0,beta,n) for n in range(N)]
B=[np.eye(2**K)]
for Cn in Cs: B=[b@c for b in B for c in Cn]
Q,_=np.linalg.qr(np.array([b.ravel() for b in B]).T)
for a in range(K):
    r=[]
    for P,name in ((X,'X'),(Z,'Z')):
        x=ombig(P,a,K); pr=(Q@(Q.conj().T@x.ravel())).reshape(x.shape)
        r.append(f'{name}{a}:{np.linalg.norm(x-pr,2):.2f}')
    print(' '.join(r))
