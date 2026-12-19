import sys,time,pycryptosat
fn=sys.argv[1];lines=open(fn).read().split('\n');Fn,nb=map(int,lines[0].split())
lin=[[] for _ in range(Fn)];quad=[[] for _ in range(Fn)]
for l in lines[1:]:
    t=l.split()
    if not t: continue
    if t[0]=='L': lin[int(t[1])].append(int(t[2]))
    else: quad[int(t[1])].append((int(t[2]),int(t[3])))
s=pycryptosat.Solver(threads=2)
x=lambda p:p+1
ymap={};nv=nb
def y(p,q):
    global nv
    if (p,q) not in ymap:
        nv+=1;v=nv;ymap[(p,q)]=v
        s.add_clause([-v,x(p)]);s.add_clause([-v,x(q)]);s.add_clause([v,-x(p),-x(q)])
    return ymap[(p,q)]
for i in range(Fn):
    vs=[x(p) for p in lin[i]]+[y(p,q) for p,q in quad[i]]
    if vs: s.add_xor_clause(vs,False)
s.add_clause([x(p) for p in range(nb)])
# symmetry: require first cell (bits 0..3) nonzero (translation)
s.add_clause([x(p) for p in range(4)])
t0=time.time();sat,sol=s.solve();dt=time.time()-t0
if sat:
    cur=[p for p in range(nb) if sol[x(p)]]
    sites=[2*(p>>2)+((p&3) in (1,3)) for p in cur]
    print(f"{fn}: SAT (chain found), span {max(sites)-min(sites)+1} sites, bits {cur}, {dt:.1f}s")
else: print(f"{fn}: UNSAT -> no chain on {nb//4} cells, {dt:.1f}s")
