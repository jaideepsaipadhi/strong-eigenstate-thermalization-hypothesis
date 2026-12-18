# Certified witness: rational Cayley-transform gate G, L=4, M=(We Wo)^2 (V=1).
import sympy as sp, mpmath as mp, itertools
mp.mp.dps=60
I=sp.I
H=sp.Matrix([[1,2+I,0,1],[2-I,-1,3,I],[0,3,2,1-I],[1,-I,1+I,0]])/3
G=(sp.eye(4)-I*H)*(sp.eye(4)+I*H).inv(); G=sp.simplify(G)
assert sp.simplify(G*G.H-sp.eye(4))==sp.zeros(4)
L=4
def bondop(G,a,b):
    M=sp.zeros(16,16)
    for s in range(16):
        bits=[(s>>(L-1-k))&1 for k in range(L)]
        cin=2*bits[a]+bits[b]
        for cout in range(4):
            g=G[cout,cin]
            if g==0: continue
            nb=bits[:]; nb[a],nb[b]=cout>>1,cout&1
            t=sum(nb[k]<<(L-1-k) for k in range(L)); M[t,s]+=g
    return M
We=bondop(G,0,1)*bondop(G,2,3); Wo=bondop(G,1,2)*bondop(G,3,0)
M=(We*Wo)**2
Mm=mp.matrix([[mp.mpc(complex(sp.N(M[i,j],70))) if False else mp.mpc(sp.re(M[i,j]).evalf(70),sp.im(M[i,j]).evalf(70)) for j in range(16)] for i in range(16)])
E,ER=mp.eig(Mm)
gap=min(abs(E[i]-E[j]) for i in range(16) for j in range(i))
worst=0;minsig=1e9
for k in range(16):
    v=ER[:,k]; v=v/mp.norm(v)
    r=mp.norm(Mm*v-E[k]*v); worst=max(worst,r)
    # product test: max over cuts of 2nd singular value; need some cut large
    s2=0
    for cut in range(1,L):
        R=mp.matrix(2**cut,2**(L-cut))
        for i in range(16): R[i>>(L-cut), i&(2**(L-cut)-1)]=v[i]
        sv=mp.svd_c(R,compute_uv=False); s2=max(s2,sv[1])
    minsig=min(minsig,s2)
print("gap",mp.nstr(gap,5),"max residual",mp.nstr(worst,5),"min over eigvecs of max 2nd sv",mp.nstr(minsig,5))
Es=sorted([complex(e) for e in E],key=lambda z:(round(z.real,8),round(z.imag,8)))
import numpy as np
cl=[];
for e in Es:
    if cl and abs(cl[-1][0]-e)<1e-20: cl[-1][1]+=1
    else: cl.append([e,1])
print([c[1] for c in cl]); 
print("min cluster sep",min(abs(a[0]-b[0]) for a in cl for b in cl if a is not b))
# the 2-dim eigenspace
idx=[];
e2=[c[0] for c in cl if c[1]==2][0]
idx=[k for k in range(16) if abs(complex(E[k])-e2)<1e-20]
A=ER[:,idx[0]];B=ER[:,idx[1]]
# eigenspace residual of span via projector check
print("span residual",mp.nstr(max(mp.norm(Mm*A-E[idx[0]]*A),mp.norm(Mm*B-E[idx[1]]*B)),5))
def resh(v,cut):
    R=[[0]*(2**(L-cut)) for _ in range(2**cut)]
    for i in range(16): R[i>>(L-cut)][i&(2**(L-cut)-1)]=v[i]
    return R
def minors(al,be):
    out=[]
    for cut in range(1,L):
        RA,RB=resh(A,cut),resh(B,cut)
        R=[[al*RA[i][j]+be*RB[i][j] for j in range(len(RA[0]))] for i in range(len(RA))]
        for i1,i2 in itertools.combinations(range(len(R)),2):
            for j1,j2 in itertools.combinations(range(len(R[0])),2):
                out.append(R[i1][j1]*R[i2][j2]-R[i1][j2]*R[i2][j1])
    return out
# minor as quadratic in t=al/be plus the point be=0
def coeffs(m_index):
    f=lambda al,be: minors(al,be)[m_index]
    c0=f(0,1); c2=f(1,0); c1=f(1,1)-c0-c2
    return c2,c1,c0
n=len(minors(1,0))
k=max(range(n),key=lambda i: sum(abs(x) for x in coeffs(i)))
c2,c1,c0=coeffs(k)
roots=[(-c1+s*mp.sqrt(c1**2-4*c2*c0))/(2*c2) for s in (1,-1)]
for t in roots:
    vals=minors(t,1); nv=mp.norm(mp.matrix([t*A[i]+B[i] for i in range(16)]))**2
    print("root: max |minor|/|v|^2 =",mp.nstr(max(abs(x) for x in vals)/nv,5))
# point be=0 (v=A): covered by single-eigvec test? check
print("A alone max|minor|",mp.nstr(max(abs(x) for x in minors(1,0)),5))
