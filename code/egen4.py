import itertools
exec(open('/tmp/g/egen3.py').read().split('out=[]')[0])
def struct(A,B,F,side):
    # side -: need Phi(B) in A_{<=-1} (x) Z0, A in A_{>=0} with A[0] in X,Y
    # side +: need Phi+(B) in Z0 (x) A_{>=1}, A in A_{<=0} with A[0] in X,Y
    FB=F(B)
    for k in FB:
        d=dict(k)
        if side=='-':
            if any(x>0 for x in d) or d.get(0)!='Z':return False
        else:
            if any(x<0 for x in d) or d.get(0)!='Z':return False
    for k in A:
        d=dict(k)
        if side=='-' and (any(x<0 for x in d) or d.get(0) not in ('X','Y')):return False
        if side=='+' and (any(x>0 for x in d) or d.get(0) not in ('X','Y')):return False
    return True
good=[]
for w in (1,2,3):
    for st in itertools.product('IXYZ',repeat=w):
        if st[0]=='I' or st[-1]=='I':continue
        s=''.join(st);found=None
        for off in range(-w+1,1):  # place A so that site 0 is some position
            A=T(P(s),off)
            for F,side in ((Phi,'-'),(Phip,'+')):
                for j in range(-6,7):
                    if struct(A,T(A,j),F,side):found=(off,side,j);break
                if found:break
            if found:break
        if found:good.append((s,found))
print(len(good),[g_[0] for g_ in good])
