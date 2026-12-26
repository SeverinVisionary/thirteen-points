#!/usr/bin/env python3
"""Separate checker for the certificates.  Python standard library only; whole numbers and fractions only.
Shares no code with the programs in making/.   usage: check_certificates.py file.jsonl[.xz] ... [-o checked.txt]

A pattern is a colouring of the pairs of n points (colour = squared distance; colour 0 has value 1,
colour i has value x_i > 0, different colours have different values) with a set of flat colour triples.
A certificate is a list of steps about one hypothetical point set with that pattern; `facts` are
polynomials that vanish there.  It must end in a contradiction.  Every polynomial that starts a chain
of reasoning is recomputed here from the pattern."""
import sys, json, lzma, re, itertools
from fractions import Fraction as Q
from math import gcd
class Bad(Exception): pass
def need(c,m='check failed'):
    if not c: raise Bad(m)
# --- polynomials: dict exponent tuple -> int/Fraction
TERM=re.compile(r'([+-]?)([^+-]+)')
def poly(s,nv):
    r={}; s=s.replace(' ','')
    pos=0
    for m in TERM.finditer(s):
        need(m.start()==pos,'parse'); pos=m.end(); c=Q(-1 if m[1]=='-' else 1); e=[0]*nv
        for f in m[2].split('*'):
            if f[0]=='x':
                a=f[1:].split('^'); i=int(a[0])-1; need(0<=i<nv,'variable'); e[i]+=int(a[1]) if len(a)>1 else 1
            else: c*=Q(f)
        e=tuple(e); r[e]=r.get(e,0)+c
    need(pos==len(s) and pos>0,'parse')
    return clean(r)
def clean(r): return {e:(c.numerator if isinstance(c,Q) and c.denominator==1 else c) for e,c in r.items() if c!=0}
def add(a,b,k=1):
    r=dict(a)
    for e,c in b.items():
        v=r.get(e,0)+k*c
        if v: r[e]=v
        else: r.pop(e,None)
    return r
def mul(a,b):
    if len(a)>len(b): a,b=b,a
    r={}
    for e,c in a.items():
        for f,d in b.items():
            g=tuple(map(int.__add__,e,f)); r[g]=r.get(g,0)+c*d
    return {e:c for e,c in r.items() if c!=0}
def scal(a,k): return {e:c*k for e,c in a.items()} if k else {}
def con(k,nv): return {(0,)*nv:k} if k else {}
# --- one variable: integer lists, low degree first; real root counts by Sturm chains
def utrim(p):
    p=list(p)
    while p and p[-1]==0: p.pop()
    return p
def uprim(p):
    g=0
    for c in p: g=gcd(g,c)
    return [c//g for c in p] if g else p
def urem(a,b):          # positive multiple of a mod b
    a=list(a); lb=b[-1]
    while len(a)>=len(b):
        k=a[-1]; s=1 if lb>0 else -1; a=[c*abs(lb) for c in a]; d=len(a)-len(b)
        for i,c in enumerate(b): a[i+d]-=k*s*c
        need(a[-1]==0); a=utrim(a)
    return a
def sturm(p):
    p=uprim(utrim(p)); need(len(p)>1); S=[p,uprim([i*c for i,c in enumerate(p)][1:])]
    while len(S[-1])>1:
        r=urem(S[-2],S[-1])
        if not r: break
        S.append(uprim([-c for c in r]))
    return S
def ev(p,x):
    v=0
    for c in reversed(p): v=v*x+c
    return v
def var(v):
    v=[x for x in v if x]; return sum((a>0)!=(b>0) for a,b in zip(v,v[1:]))
def at(S,x): return var([ev(p,x) for p in S])
def inf(S,s): return var([p[-1]*(s if len(p)%2==0 else 1) for p in S])
def noroot(p,positive):
    """True if p has no real root > 0 (positive) / no real root other than 0"""
    p=utrim(p); need(p)
    while p[0]==0: p=p[1:]
    if len(p)==1: return True
    S=sturm(p); return (at(S,0) if positive else inf(S,-1))==inf(S,1)
# --- the pattern
class Pat:
    def __init__(s,line):
        a,b=line.split('|'); a=[int(z) for z in a.split()]; n=s.n=a[0]; need(len(a)==1+n*(n-1)//2); it=iter(a[1:]); s.c={}
        for j in range(1,n):
            for i in range(j): s.c[i,j]=s.c[j,i]=next(it)
        m=max(a[1:])+1; need(set(a[1:])==set(range(m))); s.nv=nv=max(m-1,1)
        un=lambda i:{tuple(int(k==i) for k in range(nv)):1}
        s.x=[con(1,nv)]+[un(i) for i in range(m-1)]; s.flat={tuple(int(z) for z in t.split('.')) for t in b.split()}
        types={s.ty(*t) for t in itertools.combinations(range(n),3)}; need(s.flat<=types); need(all(t==tuple(sorted(t)) for t in s.flat))
        s.pos=[s.x[i] for i in range(1,m)]; s.non=[]
        for i in range(m):
            for j in range(i): s.non.append(add(s.x[i],s.x[j],-1))
        s.nz=[p for p in s.pos+s.non]
        for t in types-s.flat:
            p=s.area(*t); s.pos.append(p); s.nz.append(p); u,v,w=t
            if u==v!=w: s.nz.append(add(scal(s.x[u],4),s.x[w],-1))     # b(4a-b) > 0
            if v==w!=u: s.nz.append(add(scal(s.x[v],4),s.x[u],-1))
        s.nzset={s.key(p) for p in s.nz}; s.posset={s.key(p,False) for p in s.pos}; s.nonset={s.key(p) for p in s.non}
    def ty(s,i,j,k): return tuple(sorted((s.c[i,j],s.c[i,k],s.c[j,k])))
    def area(s,a,b,c):          # 16 * area squared
        a,b,c=s.x[a],s.x[b],s.x[c]; r=scal(add(add(mul(a,b),mul(b,c)),mul(a,c)),2)
        for z in (a,b,c): r=add(r,mul(z,z),-1)
        return r
    def key(s,p,sign=True):     # up to positive (or any nonzero) factor
        k=sorted(p.items()); 
        if not k: return ()
        l=k[0][1] if sign else abs(k[0][1]); return tuple((e,Q(c)/l) for e,c in k)
    def gram(s,o,i,j):          # 2 <i-o, j-o>
        r=add(s.x[s.c[o,i]],s.x[s.c[o,j]]); return r if i==j else add(r,s.x[s.c[i,j]],-1)
    def det(s,M):
        r={}
        for (i,j,k),sg in (((0,1,2),1),((1,2,0),1),((2,0,1),1),((0,2,1),-1),((1,0,2),-1),((2,1,0),-1)): r=add(r,mul(mul(M[0][i],M[1][j]),M[2][k]),sg)
        return r
    def eq(s,l):
        if l[0]=='F': need(tuple(l[1:]) in s.flat); return s.area(*l[1:])
        v=l[1:]; need(len(set(v))==len(v) and all(0<=z<s.n for z in v))
        if l[0]=='G': need(len(v)==4); o=v[0]; return s.det([[s.gram(o,i,j) for j in v[1:]] for i in v[1:]])
        need(l[0]=='M' and len(v)==5); o,a,b,p,r=v; return s.det([[s.gram(o,i,j) for j in (a,b,r)] for i in (a,b,p)])
    def nonzero(s,p):
        """p cannot vanish: listed as nonzero, or all coefficients of one sign (all x_i > 0)"""
        if not p: return False
        v=list(p.values()); return all(c>0 for c in v) or all(c<0 for c in v) or s.key(p) in s.nzset
    def positive(s,p): return s.key(p,False) in s.posset or (p and all(c>0 for c in p.values()))
def lift(P,K,L):
    r={}
    for i,q in L: need(0<=i<len(K)); r=add(r,mul(K[i],poly(q,P.nv)))
    return r
def chain(P,K,r,US,Ls):
    """u_0=1, r*u_k = u_{k+1} at the point; returns the numerators and denominators"""
    U=[(poly(u,P.nv) if u!='0' else {},d) for u,d in US]; need(all(isinstance(d,int) and d>0 for _,d in U)); need(len(Ls)==len(U)-1)
    need(U[0][0]==con(U[0][1],P.nv))
    for k,L in enumerate(Ls):
        t=add(scal(mul(r,U[k][0]),U[k+1][1]),U[k+1][0],-U[k][1]); need(t==lift(P,K,L),'chain')
    return U
def comb(co,U):
    r={}
    for c,(u,d) in zip(co,U): r=add(r,u,Q(c)/d)
    return clean(r)
def steps(P,K,S):
    """verify that the steps lead to a contradiction"""
    K=list(K)
    for st in S:
        k=st[0]
        if k=='eq': K.append(P.eq(st[1])); continue
        if k=='nz':          # p in ideal, p = c * prod f^e * prod h, h nonzero
            _,L,p,c,fs,hs,subs=st; p=poly(p,P.nv); need(p==lift(P,K,L),'lift'); r=con(Q(c),P.nv); need(r)
            F=[poly(f,P.nv) for f,e in fs]
            for f,(_,e) in zip(F,fs):
                need(isinstance(e,int) and e>0)
                for _ in range(e): r=mul(r,f)
            for h in hs: h=poly(h,P.nv); need(P.nonzero(h),'not known nonzero'); r=mul(r,h)
            need(clean(r)==p,'product')
            if not F: return
            if len(F)==1 and not subs: K.append(F[0]); continue
            need(len(subs)==len(F))
            for f,T in zip(F,subs): steps(P,K+[f],T)
            return
        if k=='ch':          # f(r)=0 with f = prod q^e; roots of dropped q are impossible values of r
            _,sg,r,US,Ls,facs,subs=st; r=poly(r,P.nv); need(P.positive(r) if sg else P.key(r) in P.nonset or P.positive(r),'sign of r'); U=chain(P,K,r,US,Ls)
            f=[1]
            for q,e,_ in facs:
                need(isinstance(e,int) and e>0 and all(type(z) is int for z in q))
                for _ in range(e):
                    g=[0]*(len(f)+len(q)-1)
                    for i,a in enumerate(f):
                        for j,b in enumerate(q): g[i+j]+=a*b
                    f=g
            need(len(f)<=len(U) and any(f)); need(comb(f,U)=={},'minimal polynomial'); keep=[]
            for q,e,kp in facs:
                if kp: keep.append(q)
                else: need(noroot(q,bool(sg)),'root exists')
            need(len(keep)==len(subs))
            for q,(w,T) in zip(keep,subs):
                w=poly(w,P.nv); need(P.key(w)==P.key(comb(q,U)),'branch'); steps(P,K+[w],T)
            return
        raise Bad('step')
    raise Bad('no contradiction')
def run(l):
    p,c=json.loads(l)
    try: steps(Pat(p),[],c); return p,None
    except (Bad,ValueError,IndexError,KeyError,TypeError,ZeroDivisionError) as e: return p,repr(e)
if __name__=='__main__':
    import multiprocessing as mp, os
    a=sys.argv[1:]; out=None
    if '-o' in a: i=a.index('-o'); out=a[i+1]; del a[i:i+2]
    good=[];bad=0
    with mp.Pool(int(os.environ.get('JOBS','4'))) as W:
        for fn in a:
            with (lzma.open(fn,'rt') if fn.endswith('.xz') else open(fn)) as f:
                for p,e in W.imap(run,f,chunksize=16):
                    if e: bad+=1; print('REJECTED',p,e)
                    else: good.append(p)
    print('certificates accepted',len(good),'rejected',bad)
    if out:
        with open(out,'w') as f: f.write(''.join(p+'\n' for p in good))
    sys.exit(bad>0)
