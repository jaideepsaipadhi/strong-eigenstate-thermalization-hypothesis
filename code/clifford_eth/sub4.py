import sys;sys.path.insert(0,'/tmp/th')
exec(open('/tmp/th/fix.py').read().split("for name,sp in [('X0',")[0])
for name,sp in [('X0Y1',{0:'X',1:'Y'}),('Z1X2',{1:'Z',2:'X'})]:
  a=seqg(mk(sp),1<<17)
  nz=np.nonzero(a[2::4])[0];print(name,'#ones in a(4n+2), n<2^15:',len(nz),'first n:',nz[:12].tolist())
  for st in (4,8):
    b=a[::st].copy();T,O=kernel_aut(b,P=300);r=checks(T,O)
    s=1-2*b.astype(float);mu=s.mean()
    dev=max(abs(s[rr::m].mean()-mu) for m in range(2,17) for rr in range(m))
    print(f'  times in {st}Z: states={r[0]} λ2={r[1]} dyadicOK={r[2]} MSB={r[3]} prim={r[4]} h={r[5]}  max residue-mean dev (m<=16)={dev:.3f}')
