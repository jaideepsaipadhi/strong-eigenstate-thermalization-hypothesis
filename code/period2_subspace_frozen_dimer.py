import numpy as np,sys,time
from scipy.linalg import expm
h=float(sys.argv[1]);L=int(sys.argv[2])
g={'sys':type('s',(),{'argv':['x',str(h),str(L)]})}
exec(open(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)),"period2_subspace.py")).read().split("# sanity")[0].replace("import numpy as np,sys,time,itertools","import numpy as np,time,itertools"),g)
Pb,_=np.linalg.qr(g['Pb']);D=2**L;ap=g['ap'];X,Y,Z=g['X'],g['Y'],g['Z']
m=np.array([1,-1])/np.sqrt(2);Fd=expm(1j*h*Z);Dd=expm(1j*np.pi/4*np.kron(Z,Z))
cands=[Dd@np.kron(m,Fd@m),Dd@np.kron(Fd@m,m)]
def proj_pair(V,a,i,j):      # apply |a><a| on sites (i,j)
    Pa=np.outer(a,a.conj()).reshape(2,2,2,2)
    M=V.reshape([2]*L+[-1]);M=np.moveaxis(M,[i,j],[0,1]);M=np.tensordot(Pa,M,axes=([2,3],[0,1]));M=np.moveaxis(M,[0,1],[i,j]);return M.reshape(D,-1)
out=[]
for nm,a in zip(('A_h','A_refl'),cands):
    for (i,j) in ((0,1),(1,2)):
        C=Pb.conj().T@proj_pair(Pb,a,i,j);w=np.linalg.eigvalsh((C+C.conj().T)/2)
        out.append('%s on (%d,%d): #eig=1: %d, next %.3f'%(nm,i,j,(w>1-1e-8).sum(),w[w<1-1e-8].max()))
    # two dimers frozen
    V2=proj_pair(proj_pair(Pb,a,0,1),a,2,3);C=Pb.conj().T@V2;w=np.linalg.eigvalsh((C+C.conj().T)/2);out.append('%s on (0,1)&(2,3): #eig=1: %d'%(nm,(w>1-1e-8).sum()))
print('L=%d h=%.2f dim P=%d | '%(L,h,Pb.shape[1])+' | '.join(out))
