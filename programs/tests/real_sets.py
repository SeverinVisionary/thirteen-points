#!/usr/bin/env python3
"""Test of Lemma 8, Lemma 9 and of the excluded list on sets that exist (decimals): no part of a real set may be dropped.
For each set: t = its number of kinds, m = its size.  Lemma 8 on the whole set; Lemma 9 on random parts of 4 to 8 points with target m;
every part of 4 or 5 points (random sample) must not be in the list of excluded patterns.   usage: real_sets.py EXCLUDED.txt [seed]     (excluded.txt from the WORKDIR of verify.sh)"""
import sys, math, random, itertools
import patterns as E
random.seed(int(sys.argv[2]) if len(sys.argv)>2 else 3)
def key(n,c,F,ix):
    b=None
    for p in itertools.permutations(ix):
        r={}; t=tuple(r.setdefault(c[p[i]][p[j]],len(r)) for j in range(1,len(p)) for i in range(j))
        if b is not None and t>b[0]: continue
        f=tuple(sorted({tuple(sorted(r[x] for x in q)) for q in (tuple(sorted((c[a][d],c[a][e],c[d][e]))) for a,d,e in itertools.combinations(p,3)) if q in F}))
        if b is None or (t,f)<b: b=(t,f)
    return b
dead=set()
for l in open(sys.argv[1]): n,c,F=E.load(l); dead.add(key(n,c,F,range(n)))
ng=lambda n,r=1,ph=0:[(r*math.cos(2*math.pi*i/n+ph),r*math.sin(2*math.pi*i/n+ph)) for i in range(n)]
S=[ng(n) for n in range(5,14)]+[ng(n)+[(0,0)] for n in range(5,14)]+[ng(k)+ng(k,r,ph)+[(0,0)] for k in (3,4,5,6) for r in (.5,2,1.618033988749895,3**.5) for ph in (0,math.pi/k)]
S+=[[(i,j) for i in range(a) for j in range(b)] for a in range(2,6) for b in range(2,5)]+[[(i+j/2,j*3**.5/2) for i in range(a) for j in range(b)] for a in range(2,5) for b in range(2,5)]+[[(i,0) for i in range(k)]+[((k-1)/2,h)] for k in range(3,9) for h in (.5,1,2.3)]
parts=l9=0
for v in S:
    n=len(v); d=lambda a,b: round((a[0]-b[0])**2+(a[1]-b[1])**2,7); ren={}
    c=[[ren.setdefault(d(a,b),len(ren)) if a!=b else -1 for b in v] for a in v]; F=set(); T=set(); fl=lambda a,b,e: abs((v[b][0]-v[a][0])*(v[e][1]-v[a][1])-(v[b][1]-v[a][1])*(v[e][0]-v[a][0]))<1e-7
    ty=lambda a,b,e: tuple(sorted((c[a][b],c[a][e],c[b][e])))
    for q in itertools.combinations(range(n),3): T.add(ty(*q)); fl(*q) and F.add(ty(*q))
    line=max([2]+[2+sum(fl(a,b,e) for e in range(n) if e!=a and e!=b) for a,b in itertools.combinations(range(n),2)])
    assert line*line//4<=len(T-F),('L8',v)
    K=max(k for k in range(2,40) if k*k//4<=len(T-F))
    for conv,t in (('N',len(T-F)),('C',len(T))):
        for _ in range(150):
            ix=random.sample(range(n),random.randint(4,min(n,8))); Q={ty(*q) for q in itertools.combinations(ix,3)}; cols={c[a][b] for a,b in itertools.combinations(ix,2)}; used=len(Q) if conv=='C' else len(Q-F); need=0
            for a in cols:
                off=on=0
                for q in Q:
                    if a not in q: continue
                    r=list(q); r.remove(a); o=1 if r[0]==r[1] else 2
                    if q in F: on+=o
                    else: off+=2*o
                on=K-2 if conv=='N' else min(on,K-2); need+=max(0,-(-(n-2-off-on)//4))
            assert need<=3*(t-used),('L9',conv,v,ix); l9+=1
    for _ in range(40):
        ix=random.sample(range(n),random.choice((4,5)) if n>4 else 4); parts+=1; assert key(n,c,F,ix) not in dead,('excluded but real',v,ix)
print('real sets',len(S),': L8 ok on all, L9 ok on',l9,'parts, none of',parts,'real parts is excluded')
