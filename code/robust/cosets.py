import sys
exec(open('cliff_classify.py').read().split('for L in (1,2,3):')[0].replace("Rs=[int(x) for x in sys.argv[1].split(',')]; G=int(sys.argv[2])","Rs=[40]; G=8"))
for name in sys.argv[1:]:
    s=tuple("IXYZ".index(c) for c in name); S=Sset(s)
    for q,p in [(2,2),(4,4),(2,1),(1,2)]:
        cnt={}
        for k,a in S: cnt[(k%q,a%p)]=cnt.get((k%q,a%p),0)+1
        print(name,(q,p),"S points per coset:",dict(sorted(cnt.items())))
