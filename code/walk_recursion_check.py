import math
g={};exec(open('/tmp/g/grid.py').read().split('Pk=[s0]')[0],g)
mul,op,add,Phi,T,c,s,h=g['mul'],g['op'],g['add'],g['Phi'],g['T'],g['c'],g['s'],g['h']
sc=lambda A,x:{k:v*x for k,v in A.items()}
I={():1}
W=mul(add(op(1,'X',s),op(1,'Y',c)),op(2,'Z'));Wt=mul(add(op(1,'X',c),op(1,'Y',-s)),op(2,'Z'))
R0=mul(op(-1,'Z'),add(op(0,'X',s),op(0,'Y',c)));R=[R0]
Zt=[op(0,'Z')]
for i in range(3):R.append(Phi(R[-1]));Zt.append(Phi(Zt[-1]))
def nrm(A):return max([abs(v) for v in A.values()]+[0])
# strings s_j = prod_{i<j}(-R_i); check s_j = Z1 * T(Zt_j)
st=[I]
for j in range(1,4):st.append(sc(mul(st[-1],R[j-1]),-1))
print('string = Z1 T(Zt_j):',[nrm(add(st[j],mul(op(1,'Z'),T(Zt[j],1)),-1)) for j in (1,2,3)])
# k=2: S=s1+s2 in {-2,0,2}
P=mul(st[1],st[2])
cosS=add(sc(add(I,P),0.5*math.cos(4*h)),sc(add(I,P,-1),0.5));sinS=sc(add(st[1],st[2]),0.5*math.sin(4*h))
lhs=Phi(Phi(W));rhs=add(mul(cosS,W),mul(sinS,Wt))
print('Phi^2(W) residual:',nrm(add(lhs,rhs,-1)))
# k=3: S in {-3,-1,1,3}: use e^{i2hS}=prod e^{i2h s_j}
def expi(sj):return add(sc(I,math.cos(2*h)),sc(sj,1j*math.sin(2*h)))
E=mul(mul(expi(st[1]),expi(st[2])),expi(st[3]))
Ec={k:v.conjugate() if isinstance(v,complex) else v for k,v in mul(mul(expi(sc(st[1],-1)),expi(sc(st[2],-1))),expi(sc(st[3],-1))).items()}
Em=mul(mul(expi(sc(st[1],-1)),expi(sc(st[2],-1))),expi(sc(st[3],-1)))
cos3=sc(add(E,Em),0.5);sin3=sc(add(E,Em,-1),-0.5j)
lhs=Phi(Phi(Phi(W)));print('Phi^3(W) residual:',nrm(add(lhs,add(mul(cos3,W),mul(sin3,Wt)),-1)))
# T^2(Zt_{k+1}) = -Zt_k Phi^k(W), k=1
print('T^2(Zt_2)+Zt_1 Phi(W):',nrm(add(T(Zt[2],2),mul(Zt[1],Phi(W)))))
