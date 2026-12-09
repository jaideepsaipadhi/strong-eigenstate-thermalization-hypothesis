O=4096
def sh(p,k): return p<<k if k>=0 else p>>(-k)
def S(p): return sh(p,1)^sh(p,-1)
def pm(a,b):
    r=0
    while b:
        lb=b&-b; r^=sh(a,lb.bit_length()-1-O); b^=lb
    return r
def sq(p):  # P(u)->P(u^2)
    r=0
    while p:
        lb=p&-p; i=lb.bit_length()-1-O; r|=1<<(2*i+O); p^=lb
    return r
one=1<<O; tau=one^S(one)
U={-1:0,0:one}
for n in range(1,300): U[n]=pm(tau,U[n-1])^U[n-2]
ok=all(U[2*n+1]==pm(tau,sq(U[n])) and U[2*n]==sq(U[n])^sq(U[n-1]) for n in range(1,149))
x,z=0,one; good=True
for t in range(1,299):
    x,z=x^z, x^S(x)^S(z)
    good&= (x==U[t-1]) and (z==(pm(S(one),U[t-1])^U[t-2]))
print("doubling formulas:",ok," x_t=U_{t-1}, z_t=sU_{t-1}+U_{t-2}:",good)
