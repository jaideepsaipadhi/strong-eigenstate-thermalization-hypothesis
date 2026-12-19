exec(open("idembase.py").read())
exec(open("idfast.py").read())
import random
random.seed(7); bad=0; tot=0
for t in range(15):
    dA=random.randint(3,12); Az=sorted({0,dA}|{i for i in range(1,dA) if random.random()<0.5})
    Aexp=[2*i for i in Az]; T0,T1,lam,n=build(Aexp)
    e1=idpow_fast(T1,6000); G=e1[:n,n:]; K=np.array(T1[:n,:n],dtype=np.int64)
    I=np.eye(n,dtype=np.int64); Kf=GF((K+I)%2).null_space()   # K-fixed vectors
    for v in np.array(Kf):
        tot+=1
        a=int((G@v)[2]%2); b=int(v[0])
        if a!=b: bad+=1
print("K-fixed vectors tested",tot,"violations of a0(Gamma x)=x_{-2}:",bad)
