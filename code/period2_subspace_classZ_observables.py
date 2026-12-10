import numpy as np,sys
h=float(sys.argv[1]);L=int(sys.argv[2])
g={'sys':type('s',(),{'argv':['x',str(h),str(L)]})}
exec(open(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)),"period2_subspace.py")).read().split("# sanity")[0].replace("import numpy as np,sys,time,itertools","import numpy as np,time,itertools"),g)
Pb,_=np.linalg.qr(g['Pb']);D=2**L;ap=g['ap'];Pm=g['Pm']
def mx(ops):
    M=Pb.reshape([2]*L+[-1])
    for j,p in ops:M=ap(M,Pm[p],j)
    A=Pb.conj().T@M.reshape(D,-1);return np.abs(np.linalg.eigvalsh((A+A.conj().T)/2)).max()
print('h=%.4f L=%d dimP=%d  max over P:  Z0Y3 %.3f | Z0Y5 %.3f | Z0Z2 %.3f | Y1Y3 %.3f | Z0Y1 %.3f | Z0 %.3f'%(h,L,Pb.shape[1],mx([(0,'Z'),(3,'Y')]),mx([(0,'Z'),(5,'Y')]),mx([(0,'Z'),(2,'Z')]),mx([(1,'Y'),(3,'Y')]),mx([(0,'Z'),(1,'Y')]),mx([(0,'Z')])))
