import itertools, sys
exec(open('cliff_classify.py').read().split('for L in (1,2,3):')[0].replace("Rs=[int(x) for x in sys.argv[1].split(',')]; G=int(sys.argv[2])","Rs=[40]; G=8"))
for name in ["XX","XY","XZ","ZX","XIX","Z","X"]:
    s=tuple("IXYZ".index(c) for c in name); S=Sset(s)
    found=[]
    for q in range(1,9):
        for p in range(1,9):
            if all((k,a) not in S and (k,-a) not in S for k in range(0,41,q) for a in range(-k-3,k+4) if a%p==0 and (k,a)!=(0,0)):
                found.append((q,p))
    print(name,"commuting sub-lattices (time step q, space step p):",found[:6])
