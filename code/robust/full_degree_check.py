# Paper C, Theorem 4.2: for every trace of degree D<=5 and every base cycle of full degree D, [y^{kD}](gamma p_k)=1 for k=1..39 (and nothing above), and degree D is all-or-nothing on each cycle.
import sys, itertools
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import gen_t as G
def prim(t):
    D=max(t); return not any(all(e%m==0 for e in t) for m in range(2,D+1))
ncyc=0; nfull=0; checked=0
for D in range(1,6):
    for bits in itertools.product((0,1),repeat=D):
        if not bits[-1]: continue
        for c0 in (0,1):
            t=frozenset(([0] if c0 else [])+[e for i,b in enumerate(bits,1) if b for e in (i,-i)])
            C=G.Circuit(t)
            for cyc in G.base_cycles(t):
                ncyc+=1
                degs={max(g) for g in cyc}
                assert degs=={D} or D not in degs, (t,cyc)   # degree D is all-or-nothing on a cycle
                if D in degs:
                    nfull+=1
                    for g in cyc:
                        for k in range(1,40):
                            v=sum(C.d(k,k*D-j) for j in g)%2   # [y^{kD}](gamma p_k)
                            w=sum(C.d(k,-k*D-j) for j in g)%2
                            assert v==1 and w==1,(t,g,k)
                            # nothing above: [y^{kD+s}] = 0 for s>0
                            assert all(sum(C.d(k,k*D+s-j) for j in g)%2==0 for s in range(1,5))
                        checked+=1
print('cycles',ncyc,'full-degree cycles',nfull,'gammas checked',checked)
