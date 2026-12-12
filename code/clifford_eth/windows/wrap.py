exec(open('chk4.py').read().split("for p in")[0])
for cells in [64,256,1024]:
    c=seqc("XIYYZY",cells); T=len(c)
    bad=[d for d in range(0,T,8) if c[d]]
    print(cells,"T",T,"first anticommuting multiple of 8:",bad[:5], " light-cone wrap time ~",cells//2)
