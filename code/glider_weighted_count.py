import numpy as np,sys
exec(open('/tmp/e/edge.py').read().split('Z0=zs')[0])
Zs=lambda j:zs[:,j%L].astype(float)
z=np.real(np.einsum('ik,i,ik->k',V.conj(),Zs(0),V));order=np.argsort(-np.abs(z))
K=L//2-1
Up=[np.eye(D)]
for t in range(K):Up.append(U@Up[-1])
def Zt(j,v,sh=0):  # T^sh Phi^j(Z0) v = U^-j Z_{sh-j} U^j v
    return Up[j].conj().T@(Zs(sh-j)*(Up[j]@v))
def stats(v):
    v=v/np.linalg.norm(v);out=[];acc=np.zeros(D,complex)
    for k in range(1,K+1):
        acc=acc+Zt(k,v,1);out.append(np.linalg.norm(acc)**2)
    return np.round(out,3)
print('L',L,'h',h,'K',K)
for k in list(order[:2])+[order[D//2]]:
    psi=V[:,k];G=sum(Zt(a,psi) for a in range(1,K+1))/K
    print(' z=%.3f  <G^2>=%.3f'%(z[k],np.linalg.norm(G)**2));print('   <N1_k^2> plain   :',stats(psi));print('   <N1_k^2> glider-w:',stats(G))
