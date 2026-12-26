#!/usr/bin/env python3
"""Planted defects: each must be caught by check_certificates.py or by check_lists.
usage: damaged.py EXCLUDED.txt CHECK_LISTS WORKDIR [parts, e.g. 123 or 456]     (the first two are files in the WORKDIR of verify.sh)"""
import sys, os, json, lzma, random, subprocess, copy
H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,os.path.dirname(H)]
from concurrent.futures import ThreadPoolExecutor
JOBS='1'
import check_certificates as K, patterns as E
ACC,CHK,W=sys.argv[1:4]; C=H+"/../certificates/patterns_4_5.jsonl.xz"; REAL=H+"/existing_4_5.txt"; PART=sys.argv[4] if len(sys.argv)>4 else '123456'; random.seed(12); ok=True; os.makedirs(W,exist_ok=True)
L=[json.loads(l) for l in lzma.open(C,'rt')]; S=random.sample(L,300)
verdict=lambda p,c: K.run(json.dumps([p,c]))[1]
def report(n,c,t):
    global ok; ok&=c==t and t>0; print(f'{n}: caught {c} of {t}',flush=True)
assert all(verdict(p,c) is None for p,c in S)
# 1 a digit inside a cofactor is changed
def cofactors(x,out):
    if isinstance(x,list):
        if len(x)==2 and type(x[0]) is int and isinstance(x[1],str): out.append(x)
        else:
            for y in x: cofactors(y,out)
    return out
c1=t1=0
for p,c in S if '1' in PART else []:
    for _ in range(3):
        z=copy.deepcopy(c); q=cofactors(z,[])
        if not q: continue
        x=random.choice(q); k=random.choice([k for k,ch in enumerate(x[1]) if ch.isdigit()]); old=x[1]; x[1]=old[:k]+str(int(old[k])%9+1)+old[k+1:]; t1+=1; c1+=verdict(p,z) is not None
'1' in PART and report('digit of a cofactor changed',c1,t1)
# 2 the last step is dropped
r=[verdict(p,c[:-1]) for p,c in S]; '2' in PART and report('last step missing',sum(x is not None for x in r),len(r))
# 3 the certificate of another pattern is given to a pattern that exists (regular pentagon, square with centre, four corners of a pentagon with ...)
real=[l.rstrip('\n') for l in open(REAL)]
r=[verdict(q,c) for q in real for p,c in L if '3' in PART and p.split()[0]==q.split()[0]]; '3' in PART and report('certificate moved to a realisable pattern',sum(x is not None for x in r),len(r))
# 4 one excluded pattern missing: the list check must then keep it (patterns with at most 3 kinds, look-ahead off)
A=[l for l in open(ACC)]
def total(lines,tag,t=3,target=0,line=3,nmax=5,conv='N'):
    d=f'{W}/{tag}'; os.makedirs(d,exist_ok=True); open(d+'/x.txt','w').writelines(lines)
    subprocess.run([CHK,conv,str(t),str(target),str(line),d,str(nmax),d+'/x.txt'],capture_output=True,env={'JOBS':JOBS}); return {n:sum(1 for _ in open(f'{d}/list_n{n}.txt')) if os.path.exists(f'{d}/list_n{n}.txt') else 0 for n in range(4,nmax+1)}
few=[i for i,l in enumerate(A) if '4' in PART and 0<E.kinds(*E.load(l),'N')<=3]; b=sum(total(A,'base').values())
with ThreadPoolExecutor(4) as T: r=list(T.map(lambda i: sum(total(A[:i]+A[i+1:],f'd{i%4}_{i}').values())>b,few))
'4' in PART and report('excluded pattern removed from the list',sum(r),len(few))
# 5 a pattern that exists is excluded by mistake: four corners of the regular 11-gon, or five; the 11-gon must disappear from the last list
JOBS='4'; g=lambda k: '%d %s |\n'%(k,' '.join(str(min(j-i,11-j+i)-1) for j in range(1,k) for i in range(j)))
r=[total(A+[E.rename(g(k))],f'g{k}',11,11,6,11,'C')[11]==0 for k in ((4,5) if '5' in PART else ())]; '5' in PART and report('part of the 11-gon wrongly excluded',sum(r),2)
# 6 a line length that L8 does not allow is refused
r=[subprocess.run([CHK,'C',str(t),str(m),str(k),W,'5',ACC],capture_output=True,text=True).stdout.startswith('L8 does not') for t,m,k in ((11,11,5),(13,13,6))]; '6' in PART and report('line length too small refused',sum(r),2)
sys.exit(not ok)
