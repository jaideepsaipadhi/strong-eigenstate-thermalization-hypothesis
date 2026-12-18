import numpy as np
def idpow_fast(M,cap=20000):
    A=np.array(M,dtype=np.uint8); P=np.eye(A.shape[0],dtype=np.uint8); seen={}
    pw=[]
    for t in range(cap):
        key=P.tobytes()
        if key in seen:
            a=seen[key]; q=t-a; kk=q
            while kk<a or kk==0: kk+=q
            # P^kk
            R=np.eye(A.shape[0],dtype=np.uint8); B=A.copy(); e=kk
            while e:
                if e&1: R=(R.astype(np.int64)@B)%2
                B=(B.astype(np.int64)@B)%2; e>>=1
            return R.astype(np.uint8)
        seen[key]=t; P=((P.astype(np.int64)@A)%2).astype(np.uint8)
    return None
