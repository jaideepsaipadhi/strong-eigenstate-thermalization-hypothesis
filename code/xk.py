exec(open('grid.py').read().split('Pk=[s0]')[0])
z=op(0,'Z');L=[z]
for i in range(4):L.append(Phi(L[-1]))
for k in range(1,6):print(k,''.join(sign(L[t],op(-k,'X')) for t in range(1,5)),''.join(sign(L[t],op(-k,'Y')) for t in range(1,5)),''.join(sign(L[t],op(-k,'Z')) for t in range(1,5)))
