# Sublattice-exclusion closure for (T^2,tau^2)-invariant states with Phi^2, Phi_+^2 ergodic.
import numpy as np,itertools,sys
h=float(sys.argv[1]);W=int(sys.argv[2]);Ws=int(sys.argv[3]);c,s=np.cos(2*h),np.sin(2*h)
PM={('X','Y'):('Z',1j),('Y','Z'):('X',1j),('Z','X'):('Y',1j),('Y','X'):('Z',-1j),('Z','Y'):('X',-1j),('X','Z'):('Y',-1j)}
def mul(A,B):
    R={}
    for ka,va in A.items():
        for kb,vb in B.items():
            d=dict(ka);v=va*vb
            for st,p in kb:
                if st not in d:d[st]=p
                elif d[st]==p:del d[st]
                else:q,ph=PM[(d[st],p)];d[st]=q;v*=ph
            k=tuple(sorted(d.items()));R[k]=R.get(k,0)+v
    return {k:v for k,v in R.items() if abs(v)>1e-13}
op=lambda j,p,v=1:{((j,p),):v}
def add(A,B):
    R=dict(A)
    for k,v in B.items():R[k]=R.get(k,0)+v
    return R
def tau1(j,p):
    if p=='Y':return op(j,'Z',-1)
    ZZ=mul(op(j-1,'Z'),op(j+1,'Z'))
    mid=add(op(j,'X',s),op(j,'Y',c)) if p=='Z' else add(op(j,'X',c),op(j,'Y',-s))
    return mul(mul(op(j-1,'Z',-1),mid),op(j+1,'Z'))
def tinv1(j,p):
    if p=='Z':return op(j,'Y',-1)
    mid=add(op(j,'Z',c),op(j,'X',-s)) if p=='Y' else add(op(j,'X',c),op(j,'Z',s))
    return mul(mul(op(j-1,'Y',-1),mid),op(j+1,'Y'))
def ev(A,f):
    R={}
    for k,v in A.items():
        t={():v}
        for st,p in k:t=mul(t,f(st,p))
        R=add(R,t)
    return {k:v for k,v in R.items() if abs(v)>1e-13}
var={}
def vid(b,k):
    m=min(st for st,_ in k);sh=m-(m%2);key=(b%2,tuple((st-sh,p) for st,p in k))
    if key not in var:var[key]=len(var)
    return var[key]
rows=[]
def rel(b,A,b2,B):
    r={}
    for k,v in A.items():
        assert k;i=vid(b,k);r[i]=r.get(i,0)+v
    for k,v in B.items():i=vid(b2,k);r[i]=r.get(i,0)-v
    rows.append(r)
base=[]
for w in range(1,W+1):
    for st in itertools.product('IXYZ',repeat=w):
        if st[0]!='I' and st[-1]!='I':base.append(st)
for st in base:
    for p in (0,1):
        k=tuple((i+p,q) for i,q in enumerate(st) if q!='I');A={k:1}
        for b in (0,1):
            rel(b,ev(A,tau1),b+1,A)     # phi_b(tau A)=phi_{b+1}(A)
            rel(b,ev(A,tinv1),b+1,A)    # phi_b(tau^-1 A)=phi_{b-1}(A)

def info(key):
    d=dict(key[1]);xs=sorted(d);st=[d.get(i,'I') for i in range(xs[0],xs[-1]+1)];return st,xs[0]
keys=list(var);n=len(var)
feat={}
for key in keys:
    st,p=info(key);w=len(st);f,l=st[0],st[-1];f2=st[1] if w>1 else 'I';l2=st[-2] if w>1 else 'I';q=(p+w-1)%2
    F=set()
    if f in 'XY':F.add(('L',p))
    if l in 'XZ':F.add(('R',q))
    if l=='Y' and l2 in 'IY':F.add(('R',(q+1)%2))
    if l in 'XY':F.add(('Rp',q))
    if f in 'XZ':F.add(('Lp',p))
    if f=='Y' and f2 in 'IY':F.add(('Lp',(p+1)%2))
    feat[key]=F
M0=np.zeros((len(rows),n),complex)
for i,r in enumerate(rows):
    for j,v in r.items():M0[i,j]+=v
name=lambda key:'b%d p%d '%(key[0],info(key)[1])+''.join(info(key)[0])
small=[k for k in keys if len(info(k)[0])<=Ws]
res={}
CH=[tuple(int(c) for c in x) for x in sys.argv[4].split(',')] if len(sys.argv)>4 else list(itertools.product((0,1),repeat=8))
for ch in CH:
    # ch[(b,a,leg)] : leg0: 0->L,1->R ; leg1: 0->Rp,1->Lp
    sel=set()
    for b in (0,1):
        for a in (0,1):
            sel.add((b,('L','R')[ch[4*b+2*a]],a));sel.add((b,('Rp','Lp')[ch[4*b+2*a+1]],a))
    keep=[i for i,key in enumerate(keys) if not any((key[0],t,a) in sel for t,a in feat[key])]
    M=M0[:,keep]
    pos={k:i for i,k in enumerate(keep)}
    u_,sv,vh=np.linalg.svd(M,full_matrices=False);rk=(sv>1e-9).sum();Qr=vh[:rk]
    sidx=[pos[var[k]] for k in small if var[k] in pos];snm=[name(k) for k in small if var[k] in pos]
    Qs=Qr[:,sidx];P=np.eye(len(sidx))-Qs.conj().T@Qs
    al=tuple(sorted(nm for nm,pp in zip(snm,np.real(np.diag(P))) if pp>1e-8))
    d=np.linalg.matrix_rank(P,1e-7) if al else 0
    res[ch]=(d,al)
from collections import Counter
print('h=%.2f W=%d Ws=%d vars=%d ; 256 cases: small-width solution dimension histogram:'%(h,W,Ws,n),sorted(Counter(v[0] for v in res.values()).items()))
pats=Counter(v for v in res.values() if v[0]>0)
for ch,v in res.items():
    if v[0]>0:print('  case',''.join(map(str,ch)),'dim',v[0],'alive',len(v[1]))
for (d,al),m in sorted(pats.items(),key=lambda x:(x[0][0],len(x[0][1])))[:12]:print('  dim %d x%d cases, %d alive:'%(d,m,len(al)),' '.join(al[:60]))
