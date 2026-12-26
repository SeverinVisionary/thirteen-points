#!/usr/bin/env python3
"""All colour patterns of 4 and of 5 points in which every triple is flat (candidates for points on one line).
Rules: no triple with three equal colours; for two points A, B no two others with the same (colour to A, colour to B) (L1, flat).
usage: lines.py 4 > l4.txt ; lines.py 5 [impossible4.txt] > l5.txt     one line per class, same format as the other lists"""
import sys, itertools
def rows(n): return [(i,j) for j in range(1,n) for i in range(j)]
def canon(n,c):
    best=None
    for p in itertools.permutations(range(n)):
        ren={}; t=tuple(ren.setdefault(c[p[i]][p[j]],len(ren)) for i,j in rows(n))
        if best is None or t<best: best=t
    return best
def show(n,t):
    c=mat(n,t); F=sorted({tuple(sorted((c[i][j],c[i][k],c[j][k]))) for i,j,k in itertools.combinations(range(n),3)})
    return f"{n} {' '.join(map(str,t))} | {' '.join('.'.join(map(str,f)) for f in F)}"
def mat(n,t):
    c=[[-1]*n for _ in range(n)]
    for (i,j),x in zip(rows(n),t): c[i][j]=c[j][i]=x
    return c
def ok(c,m):   # rules on points 0..m-1
    for a,b in itertools.combinations(range(m),2):
        s=[(c[a][y],c[b][y]) for y in range(m) if y!=a and y!=b]
        if len(set(s))<len(s) or any(x==y==c[a][b] for x,y in s): return False
    return True
def grow(n,parents,no4):
    out=set()
    for t in parents:
        c=[r+[-1] for r in mat(n-1,t)]+[[-1]*n]; top=max(t)+1
        def rec(i,m):
            if i==n-1:
                if ok(c,n) and not (n==5 and any(canon(4,[[c[a][b] for b in q] for a in q]) in no4 for q in itertools.combinations(range(5),4))): out.add(canon(n,c))
                return
            for x in range(m+1):
                if sum(c[n-1][j]==x for j in range(i))<2: c[i][n-1]=c[n-1][i]=x; rec(i+1,max(m,x+1))
            c[i][n-1]=c[n-1][i]=-1
        rec(0,top)
    return out
n=int(sys.argv[1]); no4=set()
if len(sys.argv)>2: no4={tuple(map(int,l.split('|')[0].split()[1:])) for l in open(sys.argv[2])}
L={canon(3,mat(3,t)) for t in ((0,0,1),(0,1,2))}
L=grow(4,L,no4); L-=no4
if n==5: L=grow(5,L,no4)
for t in sorted(L): print(show(n,t))
