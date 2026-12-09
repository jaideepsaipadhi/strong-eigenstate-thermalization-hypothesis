g={};exec(open('/tmp/g/grid.py').read().split('Pk=[s0]')[0],g)
op,Phi,T,sign=g['op'],g['Phi'],g['T'],g['sign']
Z=[op(0,'Z')]
for i in range(3):Z.append(Phi(Z[-1]))
print('rows a=0..3, cols j=0..3: sign(Zt_a, T^x Zt_j)')
for x in (1,2,3):
    print('x=%d'%x,[''.join(sign(Z[a],T(Z[j],x)) for j in range(4)) for a in range(4)])
