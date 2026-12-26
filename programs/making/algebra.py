"""Exact decision for patterns: polynomials in the squared distances x0=1,x1,...
Returns branches (irreducible-ish pieces) or [] when impossible.  Used by the search; the
certificates are written by certify.py and read by the separate checker."""
import ast, itertools, os, select, signal, sys, time
from flint import fmpz_mpoly_ctx, Ordering, fmpz_mpoly_vec, fmpq, fmpq_mat, fmpz_poly, fmpq_poly, arb, ctx as flintctx
_ctx={}
def ctx(m):
    if m not in _ctx: _ctx[m]=fmpz_mpoly_ctx.get([f"x{i}" for i in range(1,max(m,2))],Ordering.degrevlex)
    return _ctx[m]
def parse(l):
    a,b=l.split('|'); a=list(map(int,a.split())); n=a[0]; c=[[None]*n for _ in range(n)]; k=1
    for j in range(1,n):
        for i in range(j): c[i][j]=c[j][i]=a[k]; k+=1
    F={tuple(map(int,q.split('.'))) for q in b.split()}
    return n,max(a[1:])+1,c,F
def tkey(*a): return tuple(sorted(a))
def det3(M): return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])+M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))
def area(a,b,c): return 2*(a*b+b*c+c*a)-a*a-b*b-c*c          # 16 area^2
def system(l):
    """(equations, nonzero polys, positive polys) ; all in Z[x1..]"""
    n,m,c,F=parse(l); C=ctx(m); X=[C.constant(1)]+list(C.gens())[:m-1]; Z=C.constant(0)
    T={tkey(c[i][j],c[i][k],c[j][k]) for i,j,k in itertools.combinations(range(n),3)}
    pos=[X[i] for i in range(1,m)]; eq=[]
    for q in sorted(T):
        A=area(*(X[i] for i in q)); (eq if q in F else pos).append(A)
    non=[X[a]-X[b] for a in range(m) for b in range(a)]
    fl=lambda i,j,k: tkey(c[i][j],c[i][k],c[j][k]) in F
    G=lambda o,i,j: X[c[o][i]]+X[c[o][j]]-(Z if i==j else X[c[i][j]])
    for q in itertools.combinations(range(n),4):
        o=q[0]; eq.append(det3([[G(o,i,j) for j in q[1:]] for i in q[1:]]))
    for q in itertools.combinations(range(n),5):
        for p,r in itertools.combinations(q,2):
            o,a,b=[z for z in q if z!=p and z!=r]
            if not fl(o,a,b): eq.append(det3([[G(o,i,j) for j in (a,b,r)] for i in (a,b,p)]))
    return C,eq,non,pos
def labelled(l):
    """the same equations with names the checker understands, in the order in which they are used"""
    n,m,c,F=parse(l); C=ctx(m); X=[C.constant(1)]+list(C.gens())[:m-1]; Z=C.constant(0); eq=[]
    G=lambda o,i,j: X[c[o][i]]+X[c[o][j]]-(Z if i==j else X[c[i][j]])
    for q in sorted(F): eq.append((['F',*q],area(*(X[i] for i in q))))
    for q in itertools.combinations(range(n),4): eq.append((['G',*q],det3([[G(q[0],i,j) for j in q[1:]] for i in q[1:]])))
    for q in itertools.combinations(range(n),5):
        for p,r in itertools.combinations(q,2):
            o,a,b=[z for z in q if z!=p and z!=r]
            if tkey(c[o][a],c[o][b],c[a][b]) not in F: eq.append((['M',o,a,b,p,r],det3([[G(o,i,j) for j in (a,b,r)] for i in (a,b,p)])))
    d={}
    for lab,p in eq:
        if p!=0: d.setdefault(str(norm(p)),(lab,p))
    return sorted(d.values(),key=lambda z:(z[1].total_degree(),len(z[1].coeffs()),str(norm(z[1]))))
def norm(p): return p if p.leading_coefficient()>0 else -p
class Limit(Exception): pass
def strip(p,bad):
    """distinct irreducible factors that may vanish"""
    _,f=p.factor(); return [norm(q) for q,e in f if str(norm(q)) not in bad and not allpos(q)]
def allpos(p):
    cs=p.coeffs(); return all(c>0 for c in cs) or all(c<0 for c in cs)   # no zero at positive x
# ---- zero-dimensional ideals: multiplication matrices, sign conditions ----
def quotient(g,C,nv,cap=200):
    """basis and multiplication matrices of Q[x]/(g), g a reduced Groebner basis; None if infinite"""
    T=[p.to_dict() for p in g]; lead=[p.monoms()[0] for p in g]
    for i in range(nv):
        if not any(sum(l)==l[i]>0 for l in lead): return None
    div=lambda a,b: all(x<=y for x,y in zip(a,b))
    B=[(0,)*nv]; k=0; seen={B[0]}
    while k<len(B):
        for i in range(nv):
            e=tuple(z+(j==i) for j,z in enumerate(B[k]))
            if e not in seen and not any(div(l,e) for l in lead): seen.add(e); B.append(e)
        k+=1
        if len(B)>cap: raise Limit
    idx={b:i for i,b in enumerate(B)}; d=len(B); ld={l:t for l,t in zip(lead,T)}; memo={}
    def nf(e):
        if e in idx: v=[fmpq(0)]*d; v[idx[e]]=fmpq(1); return v
        if e in memo: return memo[e]
        if e in ld:
            t=ld[e]; lc=t[e]; v=[fmpq(0)]*d
            for q,c in t.items():
                if q!=e: w=nf(q); r=fmpq(-c)/lc; v=[x+r*y for x,y in zip(v,w)]
        else:
            for i in range(nv):
                if e[i]:
                    f=tuple(z-(j==i) for j,z in enumerate(e))
                    if f not in idx: break
            w=nf(f); v=[fmpq(0)]*d
            for b,x in zip(B,w):
                if x!=0: u=nf(tuple(z+(j==i) for j,z in enumerate(b))); v=[p+x*q for p,q in zip(v,u)]
        memo[e]=v; return v
    M=[]
    for i in range(nv):
        cols=[nf(tuple(z+(j==i) for j,z in enumerate(b))) for b in B]
        M.append(fmpq_mat(d,d,[cols[c][r] for r in range(d) for c in range(d)]))
    return B,M
def matof(p,M,d):
    I=fmpq_mat(d,d,[int(i==j) for i in range(d) for j in range(d)]); R=fmpq_mat(d,d); pw=[{0:I} for _ in M]
    def P(i,e):
        if e not in pw[i]: pw[i][e]=P(i,e-1)*M[i]
        return pw[i][e]
    for mo,c in p.to_dict().items():
        A=I
        for i,e in enumerate(mo):
            if e: A=A*P(i,e)
        R=R+A*fmpq(c)
    return R
def zpoly(q): return fmpz_poly([int(c) for c in q.numer().coeffs()])
def realroots(f):
    return [r.real for r,_ in f.complex_roots() if r.imag==0]
def possible(f,sign):
    """can the irreducible integer polynomial f vanish at an admissible real number?"""
    if f.degree()==1: 
        z=fmpq(-f[0],f[1]); return z>0 if sign else z!=0
    rs=realroots(f); return any(r>0 for r in rs) if sign else bool(rs)
def compose(f,r,C):
    v=C.constant(0)
    for i in range(f.degree(),-1,-1): v=v*r+C.constant(int(f[i]))
    return v
def horner(q,r):
    v=arb(0)
    for c in reversed(q.coeffs()): v=v*r+arb(c)
    return v
def zerodim(g,C,nv,non,pos):
    """returns ('dead',..)|('split',[polys])|('alive',number of real realisations)|None"""
    Q=quotient(g,C,nv)
    if Q is None: return None
    B,M=Q; d=len(B)
    mats={}
    for sg,L in ((1,pos),(0,non)):
        for r in L:
            if r.is_constant(): continue
            A=matof(r,M,d); mats[str(r)]=A; f=zpoly(A.minpoly()); fs=f.factor()[1]
            ok=[q for q,e in fs if possible(q,sg)]
            if not ok: return ('dead',str(r))
            if len(ok)<len(fs) or len(ok)>1 or fs[0][1]>1: return ('split',[norm(compose(q,r,C)) for q in ok])
    # every value generates a field; find a separating element
    e0=[fmpq(int(b==(0,)*nv)) for b in B]
    for tr in range(1,60):
        cs=[pow(tr,i) if i else 1 for i in range(nv)]; A=fmpq_mat(d,d); th=C.constant(0)
        for c,m,x in zip(cs,M,C.gens()): A=A+m*fmpq(c); th=th+c*x
        f=zpoly(A.minpoly()); fs=f.factor()[1]
        if len(fs)>1 or fs[0][1]>1:
            ok=[q for q,e in fs if possible(q,1)]
            return ('split',[norm(compose(q,th,C)) for q in ok]) if ok else ('dead',str(th))
        if f.degree()==d: break
    else: raise Limit
    # powers of theta applied to 1
    v=fmpq_mat(d,1,e0); cols=[]; 
    for _ in range(d): cols.append(v); v=A*v
    P=fmpq_mat(d,d,[cols[c][r,0] for r in range(d) for c in range(d)]); alive=0
    polys=[]
    for r in pos:
        if not r.is_constant(): polys.append(fmpq_poly([ z for z in P.solve(mats[str(r)]*fmpq_mat(d,1,e0)).entries()]))
    old=flintctx.prec; flintctx.prec=400
    for r in [r for r in realroots(f)]:
        sg=[horner(q,r) for q in polys]
        if any(not(s>0) and not(s<0) for s in sg): flintctx.prec=old; raise Limit
        alive+=all(s>0 for s in sg)
    flintctx.prec=old
    return ('alive',alive) if alive else ('dead','signs')
GBLIM=(250,400,600); NEW=6
def gb(S,C):
    S=sorted(S,key=lambda p:(p.total_degree(),len(p.coeffs())))
    v,ok=fmpz_mpoly_vec(S,C).buchberger_naive(limits=GBLIM)
    if not ok: raise Limit
    return [norm(p) for p in v.autoreduction()]
def decompose(l,maxbr=400,real=True):
    C,eq,non,pos=system(l); nv=len(C.gens()); m=parse(l)[1]; bad=set()
    if m==1: eq=[p for p in eq if p!=0]; return [] if eq else [[]]
    for p in non+pos:
        for q,e in p.factor()[1]: bad.add(str(norm(q)))
    eq={str(norm(p)):norm(p) for p in eq if p!=0}; eq=sorted(eq.values(),key=lambda p:(p.total_degree(),len(p.coeffs()),str(p)))
    # node: (generators, index of the first equation not yet used, whether the generators are a reduced basis)
    done=[]; stack=[([],0,True)]; cnt=0
    while stack:
        cnt+=1
        if cnt>maxbr: raise Limit
        P,k,isgb=stack.pop()
        if isgb:                       # bring in the next equations that are not already implied
            new=[]; V=fmpz_mpoly_vec(P,C) if P else None
            while k<len(eq) and len(new)<NEW:
                p=eq[k]; k+=1
                if P: p=p.reduction_primitive_part(V)
                if p!=0: new.append(p)
            if not new:
                if not P: done.append([]); continue
                z=zerodim(P,C,nv,non,pos) if real else None
                if z is not None:
                    if z[0]=='dead': continue
                    if z[0]=='split':
                        for q in z[1]: stack.append((P+[q],k,False))
                        continue
                done.append(P); continue
            P=P+new
        S={}; split=None; dead=False
        for p in P:
            if p==0: continue
            f=strip(p,bad) if not p.is_constant() else []
            if not f: dead=True; break
            if len(f)>1 and (split is None or len(f)<len(split)): split=f
            r=f[0]
            for q in f[1:]: r=r*q
            r=norm(r); S[str(r)]=r
        if dead: continue
        S=list(S.values())
        if split is not None:
            pr=split[0]
            for q in split[1:]: pr=pr*q
            pr=norm(pr); rest=[p for p in S if p!=pr]
            for q in split: stack.append((rest+[q],k,False))
            continue
        g=gb(S,C); same=sorted(map(str,g))==sorted(map(str,S))
        stack.append((g,k,same))
    return done
def guarded(l,TL,mem={}):
    """decompose in a child process that is killed after TL seconds; None = not decided (kept alive)"""
    r,w=os.pipe(); pid=os.fork()
    if pid==0:
        os.close(r)
        try:
            try: o=repr([[str(p) for p in b] for b in decompose(l)])
            except Limit: o='None'
            with os.fdopen(w,'w') as f: f.write(o+'#')
        finally: os._exit(0)
    os.close(w); o=b''; end=time.time()+TL
    while True:
        k,_,_=select.select([r],[],[],max(0,end-time.time()))
        if not k: os.kill(pid,signal.SIGKILL); break
        z=os.read(r,1<<16)
        if not z: break
        o+=z
    os.close(r); os.waitpid(pid,0)
    return ast.literal_eval(o[:-1].decode()) if o.endswith(b'#') else None
if __name__=='__main__':
    import multiprocessing as mp
    TL=float(sys.argv[3]) if len(sys.argv)>3 else 5
    L=[l.rstrip('\n') for l in open(sys.argv[1])]; out=sys.argv[2]
    def job(l): return l,guarded(l,TL)
    t=time.time(); al=dead=lim=0
    with mp.Pool(int(os.environ.get('JOBS','4'))) as P, open(out+'.part','w') as f, open(out+'.br','w') as g:
        for l,r in P.imap(job,L,chunksize=4):
            if r is None: lim+=1
            if r==[]: dead+=1; continue
            al+=1; f.write(l+'\n'); g.write(l+' => '+('LIMIT' if r is None else ' ;; '.join(', '.join(map(str,b)) for b in r))+'\n')
    os.rename(out+'.part',out)      # the list appears only when it is complete
    print(sys.argv[1],'in',len(L),'dead',dead,'alive',al,'limit',lim,'%.1fs'%(time.time()-t))
