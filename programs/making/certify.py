"""Write certificates for impossible patterns.  Same decisions as algebra.decompose, but every used
polynomial is written as an explicit combination of the starting equations (cofactors from Singular's
`lift`).  Format: see README.md.   usage: certify.py dead.txt out.jsonl.xz [seconds]"""
import itertools, json, lzma, math, os, random, subprocess, sys, time, signal
import algebra as A
from flint import fmpz_mpoly_vec, fmpq, fmpq_mat, fmpq_poly
norm=A.norm
class Sing:
    def __init__(s):
        s.p=subprocess.Popen(['Singular','-q','--no-rc'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True,bufsize=1)
        s.p.stdin.write('option(noredefine); short=0; int i;int j;\n'); s.nv=None
    def lift(s,nv,K,T):
        """for each t in T: list of (index, cofactor string) and denominator, den*t = sum cof*K"""
        w=s.p.stdin
        if s.nv!=nv: w.write(f'ring R{nv}=0,(x(1..{nv})),dp; short=0;\n'.replace(f'x(1..{nv})',','.join(f'x{i}' for i in range(1,nv+1)))); s.nv=nv
        w.write(f'setring R{nv};\n')
        w.write('ideal I='+',\n'.join(map(str,K))+';\nideal T='+',\n'.join(map(str,T))+';\nmatrix M=lift(I,T);\n')
        w.write('for(j=1;j<=ncols(M);j++){for(i=1;i<=nrows(M);i++){if(M[i,j]!=0){print(string(i)+" "+string(j)+" "+string(M[i,j]));}}}\n"END";kill I,T,M;\n'); w.flush()
        out=[[] for _ in T]
        while True:
            l=s.p.stdout.readline()
            if not l: raise RuntimeError('Singular died')
            l=l.strip()
            if l=='END': break
            if l.startswith('//') or not l: continue
            if '?' in l: raise RuntimeError(l)
            i,j,q=l.split(' ',2); out[int(j)-1].append([int(i)-1,q])
        return out
SG=None
def stop(g):
    if g is not None: g.p.kill(); g.p.wait()
def qpoly(coefs,U,C):
    """sum coefs[k]*U[k] cleared of denominators -> integer polynomial"""
    d=1
    for c in coefs: d=int(c.q)*d//math.gcd(int(c.q),d)
    v=C.constant(0)
    for c,u in zip(coefs,U): v=v+u*int(c*d)
    return v,d
def order(eq,seed):
    if seed:
        eq=list(eq); random.Random(seed).shuffle(eq); eq.sort(key=lambda z:z[1].total_degree() if seed%2 else len(z[1].coeffs()))
    return eq
class Cert:
    def __init__(s,l):
        s.l=l; s.C,_,s.non,s.pos=A.system(l); s.nv=len(s.C.gens()); s.eq=order(A.labelled(l),getattr(A,'SEED',0)); s.bad=set()
        for p in s.non+s.pos:
            for q,e in p.factor()[1]: s.bad.add(str(norm(q)))
        s.n=0
    def lift(s,K,T):
        global SG
        if SG is None: SG=Sing()
        for t in T: assert t!=0
        return SG.lift(s.nv,[k for k in K],T)
    def node(s,K,P,k,isgb):
        """K facts (polynomials); P generators of the same ideal.  returns list of steps"""
        C=s.C; steps=[]
        while True:
            s.n+=1
            if s.n>300: raise A.Limit
            if isgb:
                new=[]; V=fmpz_mpoly_vec(P,C) if P else None
                while k<len(s.eq) and len(new)<A.NEW:
                    lab,p=s.eq[k]; k+=1; q=p.reduction_primitive_part(V) if P else p
                    if q!=0: new.append(q); K=K+[p]; steps.append(['eq',lab])
                if not new:
                    z=s.zero(K,P,k)
                    if z is None: raise ValueError('alive')
                    steps.append(z); return steps
                P=P+new
            Q=[]; split=None; seen=set()
            for p in P:
                if p==0: continue
                c,fs=p.factor(); keep=[]; h=[]
                for q,e in fs:
                    if str(norm(q)) in s.bad or A.allpos(q): h+= [q]*e
                    else: keep.append(q)
                # p = c*prod(fs^e); radical of the surviving part vanishes
                ex=[[str(q),e] for q,e in fs if not(str(norm(q)) in s.bad or A.allpos(q))]
                if not keep:
                    L=s.lift(K,[p])[0]; steps.append(['nz',L,str(p),str(c),[],[str(q) for q in h],[]]); return steps
                if len(keep)>1:
                    if split is None or len(keep)<len(split[1]): split=(p,keep,ex,h,c)
                r=keep[0]
                for q in keep[1:]: r=r*q
                r=norm(r) if len(keep)==1 else norm(p)      # only single factors are replaced: the rest splits later
                if str(r) in seen: continue
                seen.add(str(r)); Q.append(r)
                if len(keep)==1 and (h or ex[0][1]>1):
                    L=s.lift(K,[p])[0]; steps.append(['nz',L,str(p),str(c),ex,[str(q) for q in h],[]]); K=K+[keep[0]]
            if split:
                p,keep,ex,h,c=split; L=s.lift(K,[p])[0]
                rest=[q for q in Q if q!=norm(p)]
                steps.append(['nz',L,str(p),str(c),ex,[str(q) for q in h],[s.node(K+[q],rest+[norm(q)],k,False) for q in keep]]); return steps
            g=A.gb(Q,C); isgb=sorted(map(str,g))==sorted(map(str,Q)); P=g
    def chain(s,K,g,r,Mr,B,d,deg):
        """normal forms u_k of r^k, k=0..deg, with r*u_k-u_{k+1} in the ideal"""
        C=s.C; mon=[C.from_dict({b:1}) for b in B]; v=fmpq_mat(d,1,[int(b==(0,)*s.nv) for b in B]); U=[]; den=[]
        for k in range(deg+1):
            p,dd=qpoly(v.entries(),mon,C); U.append(p); den.append(dd); v=Mr*v
        T=[];ix=[]
        for k in range(deg):   # u_k = U[k]/den[k]
            t=r*U[k]*den[k+1]-U[k+1]*den[k]
            if t!=0: ix.append(k); T.append(t)
        Ls=s.lift(K,T) if T else []; out=[[] for _ in range(deg)]
        for k,L in zip(ix,Ls): out[k]=L
        return U,den,[[str(u),dd] for u,dd in zip(U,den)],out
    def comb(s,coefs,U,den): return qpoly([fmpq(c)/dd for c,dd in zip(coefs,den)],U,s.C)
    def zero(s,K,g,k):
        C=s.C; Q=A.quotient(g,C,s.nv) if g else None
        if Q is None: return None
        B,M=Q; d=len(B); mats={}; e0=fmpq_mat(d,1,[int(b==(0,)*s.nv) for b in B]); todo=[(1,r) for r in s.pos if not r.is_constant()]+[(0,r) for r in s.non if not r.is_constant()]
        def branch(sg,r,A_,f,fs):
            deg=f.degree(); U,den,US,Ls=s.chain(K,g,r,A_,B,d,deg); ok=[q for q,e in fs if A.possible(q,sg)]
            facs=[[[int(x) for x in q.coeffs()],e,int(any(q==o for o in ok))] for q,e in fs]; sub=[]
            for q in ok:
                w=norm(s.comb([int(x) for x in q.coeffs()],U,den)[0]); sub.append([str(w),s.node(K+[w],g+[w],k,False)])
            return ['ch',sg,str(r),US,Ls,facs,sub]
        for sg,r in todo:
            Ar=A.matof(r,M,d); mats[str(r)]=Ar; f=A.zpoly(Ar.minpoly()); fs=f.factor()[1]; ok=[q for q,e in fs if A.possible(q,sg)]
            if len(ok)<len(fs) or len(ok)>1 or fs[0][1]>1: return branch(sg,r,Ar,f,fs)
        for tr in range(1,60):
            cs=[pow(tr,i) if i else 1 for i in range(s.nv)]; At=fmpq_mat(d,d); th=C.constant(0)
            for c,m,x in zip(cs,M,C.gens()): At=At+m*fmpq(c); th=th+c*x
            f=A.zpoly(At.minpoly()); fs=f.factor()[1]
            if len(fs)>1 or fs[0][1]>1: return branch(1,th,At,f,fs)
            if f.degree()==d: break
        else: raise A.Limit
        U,den,US,Ls=s.chain(K,g,th,At,B,d,d); v=e0; cols=[]
        for _ in range(d): cols.append(v); v=At*v
        Pm=fmpq_mat(d,d,[cols[c][i,0] for i in range(d) for c in range(d)]); A.flintctx.prec=400
        roots=[r for r in A.realroots(f) if r>0]; need=set(range(len(roots))); used=[]; expr={}
        for sg,r in todo:
            if not sg: continue
            rho=Pm.solve(mats[str(r)]*e0).entries(); po=fmpq_poly(rho); neg={i for i in need if A.horner(po,roots[i])<0}
            if neg: need-=neg; used.append((r,rho))
        A.flintctx.prec=53
        if need: raise ValueError('alive')
        T=[];meta=[]
        for r,rho in used:
            w,dd=s.comb(rho,U,den); t=r*dd-w; T.append(t); meta.append([str(r),[str(c) for c in rho],dd])
        ix=[i for i,t in enumerate(T) if t!=0]; L=s.lift(K,[T[i] for i in ix]) if ix else []; LL=[[] for _ in T]
        for i,q in zip(ix,L): LL[i]=q
        return ['sg',str(th),US,Ls,[int(x) for x in f.coeffs()],[m+[q] for m,q in zip(meta,LL)]]
def cert(l):
    c=Cert(l); return c.node([],[],0,True)
def worker(L,TL):
    """child process: one line of output per pattern"""
    global SG
    def onalarm(*a): raise A.Limit
    signal.signal(signal.SIGALRM,onalarm)
    # try several orders of work, keep the shortest certificate; seed: other order of equations
    plan=[(k,0) for k in (1,2,4,3,6,10,8,16)]+[(k,seed) for seed in (1,2,3,4) for k in (2,1,3,4)]
    for l in L:
        best=None; e=''
        for z,(new,seed) in enumerate(plan):
            if best and z>2: break
            A.NEW=new; A.SEED=seed; A.GBLIM=(250,400,600) if z<8 else (600,1500,3000); signal.alarm(TL)
            try:
                r=json.dumps([l,cert(l)],separators=(',',':'))
                if best is None or len(r)<len(best): best=r
            except Exception as x: e+=repr(x)[:80]+' '; SG=stop(SG)
            signal.alarm(0)
            if best and len(best)<1500: break
        print(best if best else 'NOCERT '+l+' '+e,flush=True)
    stop(SG)
def supervise(L,TL):
    """run a child on L; whatever it leaves undone (killed, out of memory, stuck) is retried one by one"""
    def lim(): resource.setrlimit(resource.RLIMIT_AS,(MEM,MEM))
    p=subprocess.Popen([sys.executable,os.path.abspath(__file__),'--worker',str(TL)],stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True,start_new_session=True,preexec_fn=lim)
    try: out=p.communicate('\n'.join(L)+'\n',timeout=60+12*TL+2*len(L))[0]
    except subprocess.TimeoutExpired:
        try: os.killpg(p.pid,signal.SIGKILL)
        except ProcessLookupError: pass
        out=p.communicate()[0]
    res={}
    for r in out.split('\n')[:-1]:          # only complete lines
        i=len(res)
        if i<len(L) and (r.startswith('NOCERT '+L[i]) or r.startswith('['+json.dumps(L[i])+',')): res[L[i]]=r
        else: break
    for l in L[len(res):]: res[l]=supervise([l],TL)[0] if len(L)>1 else 'NOCERT '+l+' process died or stuck'
    return [res[l] for l in L]
if __name__=='__main__':
    if sys.argv[1]=='--worker': worker(sys.stdin.read().split('\n')[:-1],int(sys.argv[2])); sys.exit()
    import resource
    from multiprocessing.pool import ThreadPool
    MEM=int(os.environ.get('MEMGB','3'))<<30; L=[l.rstrip('\n') for l in open(sys.argv[1])]; TL=int(sys.argv[3]) if len(sys.argv)>3 else 60
    assert len(set(L))==len(L)
    t=time.time(); bad=0; n=0
    with ThreadPool(int(os.environ.get('JOBS','4'))) as P, lzma.open(sys.argv[2]+'.part','wt') as f:
        for R in P.imap(lambda c: supervise(c,TL),[L[i:i+40] for i in range(0,len(L),40)]):
            for r in R:
                n+=1
                if r.startswith('NOCERT'): bad+=1; print(r,flush=True)
                else: f.write(r+'\n')
            if n%2000==0: print('done',n,'of',len(L),'%.0fs'%(time.time()-t),flush=True)
    assert n==len(L)
    os.rename(sys.argv[2]+'.part',sys.argv[2]); print(sys.argv[1],len(L),'without certificate',bad,'%.1fs'%(time.time()-t))
