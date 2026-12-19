import itertools,sys
L=open('cand.txt').read().split('\n')
def mat(s): return [[int(c) for c in r] for r in s.split(',')]
A,B,D=mat(L[0]),mat(L[1]),mat(L[2]); s1=list(map(int,L[3].split())); s2=list(map(int,L[4].split()))
Q=3;C=6
# Laurent polys as frozenset of exponents
def padd(a,b): return a^b
def pmul(a,b):
    r=set()
    for i in a:
        for j in b: r^={i+j}
    return frozenset(r)
Z=frozenset(); ONE=frozenset([0])
def cmat(M): return [[ONE if M[i][j] else Z for j in range(C)] for i in range(C)]
def shiftm(s): return [[frozenset([s[i//2]]) if i==j else Z for j in range(C)] for i in range(C)]
def mm(X,Y):
    R=[[Z]*C for _ in range(C)]
    for i in range(C):
        for k in range(C):
            if X[i][k]:
                for j in range(C):
                    if Y[k][j]: R[i][j]=R[i][j]^pmul(X[i][k],Y[k][j])
    return R
M=mm(cmat(D),mm(shiftm(s2),mm(cmat(B),mm(shiftm(s1),cmat(A)))))
def show(p): return '+'.join(('x^%d'%e if e else '1') for e in sorted(p)) or '0'
for i in range(C): print(' | '.join(show(M[i][j]).ljust(14) for j in range(C)))
M0=[[len(M[i][j])%2 for j in range(C)] for i in range(C)]
def m2(X,Y): return [[sum(X[i][k]&Y[k][j] for k in range(C))%2 for j in range(C)] for i in range(C)]
I=[[int(i==j) for j in range(C)] for i in range(C)]
P=M0;r=1
while P!=I: P=m2(P,M0);r+=1
print('order of M(1):',r)
import pickle;pickle.dump(M,open('M.pkl','wb'))
