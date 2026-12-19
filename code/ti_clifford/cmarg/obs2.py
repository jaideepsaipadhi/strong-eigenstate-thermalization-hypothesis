import sys
exec(open('/tmp/l3.py').read().split("random.seed(7)")[0])
A={0,2,8};b={1,-2};tau=A^b;ab1=lp(A,b)^{0}
DW=60
def sq(S): return {2*e for e in S if abs(2*e)<=DW}
def tr(S): return {e for e in S if abs(e)<=DW}
def T0(X,Y): return (sq(X^Y), tr(lp(tau,sq(Y))))
def T1(X,Y): return (tr(lp(tau,sq(X))), sq(X^Y))
def obs_word(m,order):
    digs=[]
    while m: digs.append(m&1); m>>=1
    if order=='rev': digs=digs[::-1]
    X,Y={0},set()
    for d in digs: X,Y=(T1 if d else T0)(X,Y)
    return X,Y
def cc(v1,w2):
    i1={-j for j in v1};i2={-j for j in w2}
    c1=lp(i1,w2)^lp(i2,v1);c0=lp(i2,lp(b,v1)^lp(ab1,w2))^lp(i1,v1^lp(A,w2));return c1,c0
def val(X,Y,c1,c0):
    return (len({e for e in X if -e in c1})+len({e for e in Y if -e in c0}))%2
# direct
M=[[A,ab1],[{0},b]]
def mm(P,Q):return [[lp(P[i][0],Q[0][j])^lp(P[i][1],Q[1][j]) for j in range(2)] for i in range(2)]
v1,w2={0,2},{1}
c1,c0=cc(v1,w2)
Mm=[[{0},set()],[set(),{0}]]
for m in range(1,20):
    Mm=mm(M,Mm)
    w=[lp(Mm[0][0],v1)^lp(Mm[0][1],w2),lp(Mm[1][0],v1)^lp(Mm[1][1],w2)]
    vb=[{-j for j in v1},{-j for j in w2}]
    d=int(0 in (lp(vb[0],w[1])^lp(vb[1],w[0])))
    print(m,d,[val(*obs_word(m,o),c1,c0) for o in ('lsb','rev')])
