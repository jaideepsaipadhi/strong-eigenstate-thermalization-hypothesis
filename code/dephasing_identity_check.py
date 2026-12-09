import numpy as np,sys
exec(open('/tmp/e/fourpt.py').read().split("print('L'")[0])
c,s=np.cos(2*h),np.sin(2*h)
for kk in [order[0],order[7],order[D//2]]:
    psi=V[:,kk];row=[]
    for t in range(1,K+1):
        lhs=np.vdot(psi,Zs(0)*Zt(t,psi))
        for sg in (1,-1):
            v=psi.copy()
            for j in range(1,t+1):v=c*v+sg*1j*s*Zt(j,v,1)
            row.append(np.vdot(psi,Zs(0)*Zt(t,v)))
        row.append(lhs)
    print(np.round(np.array(row).reshape(-1,3),4))
