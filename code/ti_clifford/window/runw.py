import sys;sys.path.insert(0,'/home/claude/win')
exec(open('/home/claude/win/t8.py').read().split('from collections')[0].replace("print(","(lambda *a,**k:None)("))
from feed import feed
W=int(sys.argv[1]);feed(Q,[c for c in strings(Q,W) if len(c)==W],f'/tmp/in{W}.txt')
