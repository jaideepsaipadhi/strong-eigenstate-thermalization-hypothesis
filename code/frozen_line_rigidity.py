import numpy as np,math
src=open('/tmp/g/close3.py').read().split("def canon")[0]
import sys;sys.argv=['x','1.1','3'];exec(src)
c,s=g['c'],g['s']
r0=mul(op(0,'Z'),add(op(1,'X',s),op(1,'Y',c)))
t1=tauA(r0,True);t2=tauA(t1,True)
show=lambda A:sorted([(''.join('%d%s'%(x,p) for x,p in k),round(complex(v).real,4)) for k,v in A.items()])
print('tau^-1(Z0 B1)=',show(t1));print('tau^-2(Z0 B1)=',show(t2),' expected (cZ2-sX2)Y3 with c,s=',round(c,4),round(s,4))
g0=mul(op(0,'Y'),op(1,'Z'));print('tau^-2(Y0 Z1)=',show(tauA(tauA(g0,True),True)))
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1]).astype(complex)
for h in [1.1,0.3,0.7,math.pi/4,math.pi/8,1.5]:
    cc,ss=math.cos(2*h),math.sin(2*h)
    P=np.kron(Z,ss*X+cc*Y);Q=np.kron(cc*Z-ss*X,Y)
    M=(np.eye(4)-P)@(np.eye(4)-P).conj().T+(np.eye(4)-Q)@(np.eye(4)-Q).conj().T
    w=np.linalg.eigvalsh(M);print('h=%.4f joint +1 eigenspace dim of {Z(x)B, (cZ-sX)(x)Y}:'%h,(w<1e-10).sum(),' gap %.4f'%w[1])
