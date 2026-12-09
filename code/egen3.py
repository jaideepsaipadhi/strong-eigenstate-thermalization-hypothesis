import itertools,sys
g={};exec(open('/tmp/g/grid.py').read().split('Pk=[s0]')[0],g)
mul,op,add,tau1,sign,T,Phi=g['mul'],g['op'],g['add'],g['tau1'],g['sign'],g['T'],g['Phi']
def Phip(A):
    R={}
    for k,v in A.items():
        t={():v}
        for s,p in k:t=mul(t,tau1(s,p))
        R=add(R,{tuple((x+1,pp) for x,pp in kk):vv for kk,vv in t.items()})
    return R
def P(s):
    A={():1}
    for i,c in enumerate(s):
        if c!='I':A=mul(A,op(i,c))
    return A
out=[]
for w in (1,2,3):
    for st in itertools.product('IXYZ',repeat=w):
        if st[0]=='I' or st[-1]=='I':continue
        s=''.join(st);A=P(s);ok=False
        for F,js in ((Phi,range(-w,2)),(Phip,range(-1,w+1))):
            for j in js:
                B=T(A,j);o=B;sg=''
                for t in (1,2,3):
                    o=F(o);sg+=sign(A,o)
                if sg=='+++':ok=True;break
            if ok:break
        if ok:out.append(s)
print(out)
