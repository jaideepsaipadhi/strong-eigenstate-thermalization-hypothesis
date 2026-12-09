import numpy as np,sys
src=open('/tmp/e/edge.py').read().split('Z0=zs')[0]
exec(src)
Zs=lambda j:zs[:,j%L].astype(float)
z=np.real(np.einsum('ik,i,ik->k',V.conj(),Zs(0),V))
order=np.argsort(-np.abs(z))
Ut=[np.eye(D)]
for t in range(1,L//2):Ut.append(U@Ut[-1])
def C(k):
    psi=V[:,k];th=np.angle(eu[k]);out=[]
    for t in range(1,L//2):
        out.append(np.real(np.exp(1j*t*th)*np.vdot(Ut[t]@(Zs(0)*psi),Zs(-t)*psi)))
    return out
print('L',L,'h',h)
for k in list(order[:3])+list(order[D//2:D//2+2]):
    print(' z=%.3f z^2=%.3f  C(t)='%(z[k],z[k]**2),np.round(C(k),3))
allC=np.array([C(k) for k in order[:40]]);print(' top40 mean z^2=%.3f mean C(t)='%np.mean(z[order[:40]]**2),np.round(allC.mean(0),3))
