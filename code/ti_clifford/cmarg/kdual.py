exec(open("idembase.py").read())
import random,numpy as np
random.seed(5); ok=0
for t in range(8):
    dA=random.randint(3,12); Az=sorted({0,dA}|{i for i in range(1,dA) if random.random()<0.5})
    T0,T1,lam,n=build([2*i for i in Az]); K=np.array(T1,dtype=int)[:n,:n]
    # predicted: row k of K (functional e_k∘K) = z^{2k}*sigma, sigma=z^-1+z^2+sum_i A_i z^{-2i}, truncated to window [-2,n-3]
    good=True
    for k in range(-2,n-2):
        pred=np.zeros(n,int)
        for e in [2*k-1,2*k+2]+[2*k-2*i for i in Az]:
            if -2<=e<=n-3: pred[e+2]^=1
        good&= (pred==K[k+2]).all()
    ok+=good; print(Az,good)
print(ok,"/8")
