"""Reading patterns, counting kinds, renaming colours in order of first use.  Standard library only."""
import itertools
def load(l):
    a,b=l.split('|'); a=[int(z) for z in a.split()]; n=a[0]; c=[[-1]*n for _ in range(n)]; it=iter(a[1:])
    for j in range(1,n):
        for i in range(j): c[i][j]=c[j][i]=next(it)
    return n,c,{tuple(map(int,t.split('.'))) for t in b.split()}
def kinds(n,c,F,conv):
    T={tuple(sorted((c[i][j],c[i][k],c[j][k]))) for i,j,k in itertools.combinations(range(n),3)}
    return len(T) if conv=='C' else len(T-F)
def rename(l):
    n,c,F=load(l); assert not F; ren={}
    return f"{n} {' '.join(str(ren.setdefault(c[i][j],len(ren))) for j in range(1,n) for i in range(j))} |\n"
