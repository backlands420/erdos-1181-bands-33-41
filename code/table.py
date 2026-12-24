import sys
B={int(l.split()[0]):(int(l.split()[1]),int(l.split()[2])) for l in open('/home/user/w/m1181/bands.txt')}
for k in range(int(sys.argv[1]),int(sys.argv[2])+1):
    try: rows=[tuple(map(int,l.split())) for l in open(f'/home/user/w/m1181/o3_{k}.txt')]
    except FileNotFoundError: continue
    if not rows: print(k,'EMPTY'); continue
    m=max(q for n,q in rows); arg=sorted(n for n,q in rows if q==m)
    print(k,B[k][0],B[k][1],m,len(arg),*arg)
