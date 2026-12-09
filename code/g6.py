import itertools,subprocess,sys
T=int(sys.argv[1]); pats=set()
for p in itertools.permutations([0,0,1,1,2,2]):
    if all(p[i]!=p[(i+1)%6] for i in range(6)): pats.add(p)
tot=0;n=0
for s in itertools.combinations(range(T),3):
    for p in pats:
        ts=[str(s[i]) for i in p]
        tot+=float(subprocess.check_output(['./word','1.1','1']+ts)); n+=1
print(T,len(pats),n,round(tot,2),round(tot/T**2,3),round(tot/T**3,4))
