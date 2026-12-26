"""Second checker for the certificates, written from the description of the format (polynomials and real roots by python-flint,
real roots by certified isolation instead of Sturm chains).  usage: certificates_second.py part file.jsonl.xz ... ; part i/m takes every m-th line"""
import sys,json,lzma,re
from itertools import combinations
import flint
from flint import fmpq,fmpz_poly,fmpq_mpoly_ctx,Ordering,arb
flint.ctx.prec=400; CT={}
def q(s): a,_,b=str(s).partition('/'); return fmpq(int(a),int(b or 1))
class No(Exception): pass
def ok(c,m):
    if not c: raise No(m)
class T:
    def __init__(s,line):
        a,b=line.split('|'); a=list(map(int,a.split())); s.n=n=a[0]; k=1; s.d={}
        for j in range(1,n):
            for i in range(j): s.d[i,j]=s.d[j,i]=a[k]; k+=1
        ok(k==len(a),'length'); s.m=max(a[1:]); ok(set(a[1:])==set(range(s.m+1)),'colours'); s.v=max(s.m,1)
        if s.v not in CT: CT[s.v]=fmpq_mpoly_ctx.get([f'x{i+1}' for i in range(s.v)],Ordering.lex)
        s.C=CT[s.v]; s.one=s.C.from_dict({(0,)*s.v:1}); g=s.C.gens(); s.val=[s.one]+list(g[:s.m]); s.fl={tuple(map(int,z.split('.'))) for z in b.split()}
        kinds={tuple(sorted((s.d[i,j],s.d[i,k],s.d[j,k]))) for i,j,k in combinations(range(n),3)}; ok(s.fl<=kinds,'flat list')
        P=[s.val[i] for i in range(1,s.m+1)]; D=[s.val[i]-s.val[j] for i,j in combinations(range(s.m+1),2)]
        for a,b,c in kinds-s.fl:
            P.append(s.heron(a,b,c))
            if a==b!=c: P.append(4*s.val[a]-s.val[c])
            if b==c!=a: P.append(4*s.val[b]-s.val[a])
        s.P=P; s.D=D
    def heron(s,a,b,c): a,b,c=s.val[a],s.val[b],s.val[c]; return 4*a*b-(a+b-c)**2                      # 16 area^2, other formula
    def dot(s,o,i,j): return 2*s.val[s.d[o,i]] if i==j else s.val[s.d[o,i]]+s.val[s.d[o,j]]-s.val[s.d[i,j]]
    def eq(s,l):
        k,*v=l
        if k=='F': ok(tuple(v) in s.fl,'not flat'); return s.heron(*v)
        ok(len(set(v))==len(v)==(4 if k=='G' else 5) and k in 'GM' and min(v)>=0 and max(v)<s.n,'points'); o=v[0]; R=v[1:4]; K=R if k=='G' else [v[1],v[2],v[4]]
        M=[[s.dot(o,i,j) for j in K] for i in R]; return M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])+M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0])
    def p(s,t):
        r={}; t=t.replace(' ','').replace('-','+-').lstrip('+')
        if t=='0': return s.one*0
        for w in t.split('+'):
            c=fmpq(1); e=[0]*s.v
            if w[0]=='-': c=-c; w=w[1:]
            for f in w.split('*'):
                m=re.fullmatch(r'x(\d+)(?:\^(\d+))?',f)
                if m: e[int(m[1])-1]+=int(m[2] or 1)
                else: ok(re.fullmatch(r'\d+(/\d+)?',f),'number'); c*=q(f)
            r[tuple(e)]=r.get(tuple(e),fmpq(0))+c
        return s.C.from_dict(r)
    def prop(s,a,b,positive=False):                       # a = k b with a number k != 0 (k > 0)
        if a==0 or b==0: return False
        k=a.leading_coefficient()/b.leading_coefficient(); return a==k*b and (not positive or k>0)
    def sign(s,a): c=a.coeffs(); return 0 if not c else 1 if min(c)>0 else -1 if max(c)<0 else 0
    def nonzero(s,a): return s.sign(a)!=0 or any(s.prop(a,b) for b in s.P+s.D)
    def positive(s,a): return s.sign(a)==1 or any(s.prop(a,b,True) for b in s.P)
def real(f,pos):                                          # certified real roots != 0 (> 0)
    f=fmpz_poly(f); ok(f!=0,'zero polynomial'); out=[]
    for g,_ in f.factor()[1]:
        if g.degree()<1 or g==fmpz_poly([0,1]): continue
        for r,_ in g.complex_roots():
            if r.imag==0:
                x=r.real; ok(not x.contains(0),'root near 0')
                if not pos or x>0: out.append(x)
            else: ok(not r.imag.contains(0),'root not separated')
    return out
def lift(t,K,L): return sum((K[i]*t.p(c) for i,c in L if i>=0),t.one*0)
def powers(t,K,r,U,L):
    V=[t.p(a)/fmpq(int(d)) for a,d in U]; ok(V[0]==t.one and len(L)==len(U)-1,'start')
    for k,l in enumerate(L): ok((r*V[k]-V[k+1])*(int(U[k][1])*int(U[k+1][1]))==lift(t,K,l),'power')
    return V
def go(t,K,S):
    K=list(K)
    for st in S:
        if st[0]=='eq': K.append(t.eq(st[1])); continue
        if st[0]=='nz':
            _,L,p,c,F,H,B=st; p=t.p(p); ok(p==lift(t,K,L),'lift'); F=[(t.p(f),int(e)) for f,e in F]; H=[t.p(h) for h in H]; ok(q(c)!=0 and all(e>0 for _,e in F) and all(t.nonzero(h) for h in H),'factor'); r=t.one*q(c)
            for f,e in F: r*=f**e
            for h in H: r*=h
            ok(r==p,'product')
            if not F: return
            if len(F)==1 and not B: K.append(F[0][0]); continue
            ok(len(B)==len(F),'branches'); [go(t,K+[f],b) for (f,_),b in zip(F,B)]; return
        if st[0]=='ch':
            _,pos,r,U,L,F,B=st; r=t.p(r); ok(t.positive(r) if pos else t.nonzero(r),'r'); V=powers(t,K,r,U,L); f=fmpz_poly([1])
            for g,e,_ in F: ok(e>0,'e'); f*=fmpz_poly([int(z) for z in g])**e
            ok(f!=0 and f.degree()<len(V) and sum((V[i]*fmpq(int(c)) for i,c in enumerate(f.coeffs())),t.one*0)==0,'relation'); keep=[g for g,e,k in F if k]; ok(all(k or not real([int(z) for z in g],pos) for g,e,k in F),'root left'); ok(len(keep)==len(B),'branches')
            for g,(w,b) in zip(keep,B): w=t.p(w); ok(t.prop(w,sum((V[i]*fmpq(int(c)) for i,c in enumerate(g)),t.one*0)),'branch'); go(t,K+[w],b)
            return
        ok(st[0]=='sg','step'); _,th,U,L,f,R=st; th=t.p(th); ok(t.sign(th)==1,'theta'); V=powers(t,K,th,U,L); f=[int(z) for z in f]; ok(len(f)<=len(V) and sum((V[i]*fmpq(c) for i,c in enumerate(f)),t.one*0)==0,'relation'); Z=[]
        for r,rho,d,l in R: r=t.p(r); rho=[q(z) for z in rho]; ok(t.positive(r) and int(d)>0 and len(rho)<=len(V) and (r-sum((V[i]*c for i,c in enumerate(rho)),t.one*0))*int(d)==lift(t,K,l),'expression'); Z.append(rho)
        for x in real(f,True): ok(any(sum((arb(c)*x**i for i,c in enumerate(rho)),arb(0))<0 for rho in Z),'sign')
        return
    raise No('no contradiction')
if __name__=='__main__':
    a,b=map(int,sys.argv[1].split('/')); good=bad=i=0
    if not 0<=a<b: sys.exit('the first argument is A/B with 0 <= A < B')
    for fn in sys.argv[2:]:
        for l in (lzma.open(fn,'rt') if fn.endswith('xz') else open(fn)):
            i+=1
            if i%b!=a: continue
            p,c=json.loads(l)
            try: go(T(p),[],c); good+=1
            except (No,ValueError,IndexError,KeyError,TypeError) as e: bad+=1; print('REFUSED',p[:80],repr(e)[:80]) if bad<6 else 0
    print('part',sys.argv[1],'accepted',good,'refused',bad)
    sys.exit(1 if bad or not good else 0)
