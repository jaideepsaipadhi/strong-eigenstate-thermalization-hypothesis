exec(open('grid.py').read().split('Pk=[s0]')[0])
def Phip(A):
    R={}
    for k,v in A.items():
        t={():v}
        for site,p in k:t=mul(t,tau1(site,p))
        t={tuple((st+1,pp) for st,pp in kk):vv for kk,vv in t.items()}
        R=add(R,t)
    return R
z=op(0,'Z');L=[z];Rr=[z]
for i in range(3):L.append(Phi(L[-1]));Rr.append(Phip(Rr[-1]))
for t in range(4):print(t,''.join(sign(L[t],Rr[s]) for s in range(4)))
print('shifted k: rows t, cols s')
for k in [-2,-1,1,2]:
    print('k',k,[''.join(sign(L[t],T(Rr[s],k)) for s in range(1,4)) for t in range(1,4)])
