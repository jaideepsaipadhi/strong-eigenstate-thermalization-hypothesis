import sys
g=open('gr.py').read()
src=g.split("def UB(a,b):")[0]+"\n"+g[g.index("def cmul"):g.index("# homomorphism test")]
exec(src)
def gadd(a,b): return [(x+y)%4 for x,y in zip(a,b)]
ONE=[1]+[0]*(k-1); ZERO=[0]*k
def ginv(u): return gpow(u,2*(Q-1)-1)
nh=T[n]
def m2(u,w):
    A,B=u;A2,B2=w
    return (gadd(gmul(A,A2),gmul(nh,gmul(B,B2))), gadd(gadd(gmul(A,B2),gmul(B,A2)),gmul(B,B2)))
def p2(u,e):
    r=(ONE,ZERO)
    while e:
        if e&1: r=m2(r,u)
        u=m2(u,u); e>>=1
    return r
def lift(x): return fvec(x)
def teich2(a,b): return p2((lift(a),lift(b)),Q*Q)
def Pg(gam): return np.diag([1j**tr4(gmul(gam,gmul(T[a],T[a]))) for a in els])
def UG(a,b):
    A,B=teich2(a,b); Bi=ginv(B)
    mu=gmul(A,Bi); lam=Bi; mu2=gmul(gadd(A,B),Bi)
    lam0=int(GF(b)**-1)
    return Fm@Pg(mu)@Fm@Sop(lam0)@Pg(mu2)@Fm
import random; random.seed(2); bad=0;tot=0
for _ in range(8):
    c1,c2=random.sample(Cn,2); c3=cmul(c1,c2)
    if c3[1]==0: continue
    M=UG(*c1)@UG(*c2); N=UG(*c3); i=np.argmax(np.abs(N.flatten()))
    r=M.flatten()[i]/N.flatten()[i]; bad+=not np.allclose(M,r*N); tot+=1
print("Q",Q,"GR-Bruhat lift homomorphic:",tot-bad,"/",tot)
# implements g?
okc=0
for (a,b) in Cn[:3]:
    U=UG(a,b)
    for (x,y) in [(1,0),(0,1)]:
        A,B=GF(a),GF(b);X,Y=GF(x),GF(y)
        L=U@Wop(x,y)@U.conj().T; R=Wop(int(A*X+GF(n)*B*Y),int(B*X+(A+B)*Y))
        i=np.argmax(np.abs(R.flatten())); okc+=np.allclose(L,L.flatten()[i]/R.flatten()[i]*R)
print("implements g:",okc,"/6")
for (x0,y0) in [(1,0),(0,1),(1,1),(2,3),(3,5)]:
    W=Wop(x0%Q,y0%Q); h=[];taus=[]
    for (a,b) in Cn:
        U=UG(a,b); h.append(np.trace(U@W)/np.trace(U)); taus.append(int((GF(1)+GF(a))/GF(b)))
    s=np.round(np.array(h)/h[0],6); ok=None
    for g in els:
        pred=np.array([(-1)**(trF(int(GF(g)*GF(t)))^trF(int(GF(g)*GF(taus[0])))) for t in taus])
        if np.allclose(s,pred): ok=g;break
    print("v",(x0,y0),"affine g=",ok, "N(v)=",int(GF(x0%Q)**2+GF(x0%Q)*GF(y0%Q)+GF(n)*GF(y0%Q)**2))
