exec(open('grid.py').read().split('Pk=[s0]')[0])
def fr(A,B):
    ac=add(mul(A,B),mul(B,A));cm=add(mul(A,B),mul(B,A),-1)
    na=sum(abs(v)**2 for v in ac.values());nc=sum(abs(v)**2 for v in cm.values())
    return na/(na+nc)
Pk=[s0]
for j in range(3):Pk.append(Phi(Pk[-1]))
for j in range(1,4):
    print(j,[round(fr(s0,T(Pk[j],n)),3) for n in range(1,2*j+1)])
