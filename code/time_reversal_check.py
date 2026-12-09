g={};exec(open('/tmp/g/grid.py').read().split('Pk=[s0]')[0],g)
mul,op,add,tau1=g['mul'],g['op'],g['add'],g['tau1']
def tau(A):
    R={}
    for k,v in A.items():
        t={():v}
        for s,p in k:t=mul(t,tau1(s,p))
        R=add(R,t)
    return R
def sig(A):
    m={'X':('X',-1),'Y':('Z',1),'Z':('Y',1)};R={}
    for k,v in A.items():
        kk=[];f=v
        for s,p in k:q,e=m[p];kk.append((s,q));f*=e
        R[tuple(kk)]=R.get(tuple(kk),0)+f
    return R
for p in 'XYZ':
    A=op(0,p);B=tau(sig(tau(sig(A))));d=add(B,A,-1)
    print(p,max([abs(v) for v in d.values()]+[0]))
A=mul(op(0,'X'),mul(op(1,'Y'),op(3,'Z')));d=add(tau(sig(tau(sig(A)))),A,-1);print('XYIZ',max([abs(v) for v in d.values()]+[0]))
