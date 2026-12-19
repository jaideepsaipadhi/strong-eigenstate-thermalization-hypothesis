exec(open('clifford_orbit.py').read().split('# greedy')[0])
fam=[(2*m+1,-m) for m in range(0,60)]
v={f:shift(orb[f[0]],f[1]) for f in fam}
diffs={}
for i in range(len(fam)):
    for j in range(i+1,len(fam)):
        diffs.setdefault(j-i,set()).add(sym(v[fam[i]],v[fam[j]]))
print("commuting differences:",[d for d,s in sorted(diffs.items()) if 0 in s])
print("mixed:",[d for d,s in diffs.items() if len(s)>1])
