// Separate completeness check.  Rebuilds the whole list from single triangles.  A pattern is dropped only when
//   (1) it has more than T kinds of triangle, (2) it breaks one of the Lemmas 1, 2, 3, 8, 9 of the paper (L1, L2, L3, L8, L9 below),
//   (3) it contains a pattern from the files given (those whose certificates were accepted by check_certificates.py), or
//   (4) a part of 6 points, not on a line, is missing from the finished list of size 6 made here.
// Shares no code with second/search.cpp: other canonical form, other bookkeeping, L9 counted pair by pair over ordered colour pairs.
// usage: check_lists N|C T target K outdir nmax excluded.txt ...
#include <algorithm>
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <mutex>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using std::string; using std::vector;
static const int COL=45, KIN=COL*(COL+1)*(COL+2)/6;
static int code(int a,int b,int c){ int lo=std::min(a,std::min(b,c)),hi=std::max(a,std::max(b,c)),mid=a+b+c-lo-hi; return hi*(hi+1)*(hi+2)/6+mid*(mid+1)/2+lo; }
enum { NONE=0, PROPER=1, FLAT=2 };
struct Pat { int n=0; int e[15][15]; unsigned char kind[KIN]; int proper=0,flats=0;
  bool flat(int i,int j,int k)const{ return kind[code(e[i][j],e[j][k],e[i][k])]==FLAT; }
  void put(int q,int v){ kind[q]=v; (v==FLAT?flats:proper)++; }
  void take(int q){ (kind[q]==FLAT?flats:proper)--; kind[q]=NONE; } };
static int T,TARGET,LINE; static bool countFlat;
static int kinds(const Pat&p){ return p.proper+(countFlat?p.flats:0); }
static void read(const string&s0,Pat&p){ std::istringstream s(s0); memset(p.kind,0,sizeof p.kind); p.proper=p.flats=0; s>>p.n; for(int j=1;j<p.n;j++)for(int i=0;i<j;i++){s>>p.e[i][j];p.e[j][i]=p.e[i][j]; if(p.e[i][j]>=COL-1)exit(3);} string w; s>>w; std::set<int> f;
  while(s>>w){ int a,b,c; if(sscanf(w.c_str(),"%d.%d.%d",&a,&b,&c)!=3)exit(3); f.insert(code(a,b,c)); }
  for(int i=0;i<p.n;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++){int q=code(p.e[i][j],p.e[j][k],p.e[i][k]); if(!p.kind[q])p.put(q,f.count(q)?FLAT:PROPER);} }
static string show(const Pat&p){ string s=std::to_string(p.n); for(int j=1;j<p.n;j++)for(int i=0;i<j;i++)s+=" "+std::to_string(p.e[i][j]); s+=" |"; std::set<std::vector<int>> f;
  for(int i=0;i<p.n;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++)if(p.flat(i,j,k)){ vector<int> v{p.e[i][j],p.e[j][k],p.e[i][k]}; std::sort(v.begin(),v.end()); f.insert(v);} for(auto&v:f)s+=" "+std::to_string(v[0])+"."+std::to_string(v[1])+"."+std::to_string(v[2]); return s; }
// largest row-by-row string over all orders of the chosen vertices (level by level); colours are named in order of first use
static string canonical(const Pat&p,const int*vs,int k){
  struct Part{ int ord[14]; signed char name[COL]; int used; }; vector<Part> cur(1),nxt; memset(cur[0].name,-1,COL); cur[0].used=0; string whole,best,row;
  for(int lev=0;lev<k;lev++){ nxt.clear(); best.clear();
    for(auto&q:cur) for(int x=0;x<k;x++){ int v=vs[x]; if(std::find(q.ord,q.ord+lev,v)!=q.ord+lev)continue; Part r=q; row.clear();
      for(int i=0;i<lev;i++){ int c=p.e[q.ord[i]][v]; if(r.name[c]<0)r.name[c]=r.used++; row+=char('a'+r.name[c]); for(int j=0;j<i;j++)row+=p.flat(q.ord[i],q.ord[j],v)?'1':'0'; }
      if(nxt.empty()||row>best){ best=row; nxt.clear(); } if(row==best){ r.ord[lev]=v; nxt.push_back(r); } }
    whole+=best; whole+='/'; cur.swap(nxt); }
  return whole; }
static const int ALLV[14]={0,1,2,3,4,5,6,7,8,9,10,11,12,13};
static std::unordered_set<string> excluded,open6; static std::set<int> exsizes; static bool useSix=false;
// lemmas, tested on the finished part {0..i} + v
static bool lemmas(const Pat&p,int v,int i){
  auto seen=[&](int z,int A,int B){ return z!=A&&z!=B&&(z<=i||z==v||(z<v&&A!=v&&B!=v)); };
  auto many=[&](int A,int B,int y){ int c=0; for(int z=0;z<=v;z++)if(seen(z,A,B)&&p.e[z][A]==p.e[y][A]&&p.e[z][B]==p.e[y][B])c++; return c>(p.flat(A,B,y)?1:2); }; // L1
  for(int x=0;x<i;x++) if(many(i,x,v)||many(v,x,i)||many(v,i,x))return false;
  int online=2; for(int x=0;x<i;x++)online+=p.flat(v,i,x); if(online>LINE)return false; // L8
  for(int x=0;x<i;x++)for(int y=0;y<x;y++){ int f=p.flat(v,i,x)+p.flat(v,i,y)+p.flat(v,x,y)+p.flat(i,x,y); if(f==2||f==3)return false; // L2
    int c=p.e[v][i]; if(c==p.e[v][x]&&c==p.e[v][y]&&c==p.e[i][x]&&c==p.e[i][y]&&c==p.e[x][y])return false; } // L3
  return true; }
// L9: room for TARGET-2 further points at a pair of each colour; every free kind serves at most 3 colours with 4 points each
static bool room(const Pat&p){ int m=0; for(int i=0;i<p.n;i++)for(int j=0;j<i;j++)m=std::max(m,p.e[i][j]+1); int missing=0;
  for(int a=0;a<m;a++){ int off=0,on=0; for(int l=0;l<m;l++)for(int r=0;r<m;r++){ int k=p.kind[code(a,l,r)]; if(k==PROPER)off+=2; if(k==FLAT)on+=1; }
    if(!countFlat||on>LINE-2)on=LINE-2; int lack=TARGET-2-off-on; while(lack>0){missing++;lack-=4;} }
  return missing<=3*(T-kinds(p)); }
struct Worker{ std::unordered_map<string,bool> memo; std::map<string,string> found; long tried=0,noroom=0;
  bool bad(const Pat&p,const int*vs,int k){ string key; signed char nm[COL]; memset(nm,-1,COL); int u=0; for(int i=1;i<k;i++)for(int j=0;j<i;j++){auto&c=nm[p.e[vs[i]][vs[j]]];if(c<0)c=u++;key+=char(c);}
    int fl=0,on=0; for(int i=0;i<k;i++)for(int j=0;j<i;j++)for(int l=0;l<j;l++){ int f=p.flat(vs[i],vs[j],vs[l]); on+=f; fl=2*fl+f; } key.append((const char*)&fl,sizeof fl);
    auto it=memo.find(key); if(it!=memo.end())return it->second; string c=canonical(p,vs,k); bool b=excluded.count(c); if(k==6&&useSix&&on<20)b=b||!open6.count(c);
    if(memo.size()>6000000)memo.clear(); memo[key]=b; return b; }
  bool anybad(const Pat&p,int v,int i){ // sets {v,i}+S, S subset of 0..i-1
    for(int m=0;m<(1<<i);m++){ int b=__builtin_popcount(m)+2; if(!exsizes.count(b))continue; int vs[14],k=0; for(int x=0;x<i;x++)if(m>>x&1)vs[k++]=x; vs[k++]=i; vs[k++]=v; if(bad(p,vs,k))return true; } return false; }
  void types(Pat&p,int v,int i,int j){ if(j==i){ if(lemmas(p,v,i)&&!anybad(p,v,i))colour(p,v,i+1); return; }
    int q=code(p.e[v][i],p.e[v][j],p.e[i][j]); if(p.kind[q]){types(p,v,i,j+1);return;} bool equal=p.e[v][i]==p.e[v][j]&&p.e[v][i]==p.e[i][j];
    if(!equal){ p.put(q,FLAT); if(kinds(p)<=T)types(p,v,i,j+1); p.take(q); } p.put(q,PROPER); if(kinds(p)<=T)types(p,v,i,j+1); p.take(q); }
  void colour(Pat&p,int v,int i){ if(i==v){ tried++; p.n=v+1; if(room(p)){ string c=canonical(p,ALLV,p.n); if(!found.count(c))found.emplace(c,show(p)); } else noroom++; p.n=v; return; }
    int top=0; for(int a=0;a<=v;a++)for(int b=0;b<a;b++)if(a<v||b<i)top=std::max(top,p.e[a][b]+1); if(top>=COL)exit(3);
    for(int c=0;c<=top;c++){ p.e[v][i]=p.e[i][v]=c; types(p,v,i,0); } } };
int main(int ac,char**av){ countFlat=av[1][0]=='C'; T=atoi(av[2]); TARGET=atoi(av[3]); LINE=atoi(av[4]); string dir=av[5]; int nmax=atoi(av[6]);
  if((LINE+1)*(LINE+1)/4<=T){puts("L8 does not allow this line length");return 2;}
  static Pat p; for(int i=7;i<ac;i++){ std::ifstream f(av[i]); if(!f){puts("missing file");return 2;} string l; while(getline(f,l))if(!l.empty()){read(l,p);excluded.insert(canonical(p,ALLV,p.n));exsizes.insert(p.n);} }
  printf("%s T=%d target=%d line=%d excluded patterns read: %zu\n",av[1],T,TARGET,LINE,excluded.size());
  vector<string> level; for(const char*s:{"3 0 0 0 |","3 0 0 1 |","3 0 1 2 |"})level.push_back(s); int threads=getenv("JOBS")?atoi(getenv("JOBS")):4;
  const size_t CHUNK=getenv("CHUNK")?atol(getenv("CHUNK")):100000; auto name=[&](int n,size_t c){ return dir+"/part_n"+std::to_string(n)+"_"+std::to_string(c)+".txt"; };
  for(int n=4;n<=nmax;n++){ std::map<string,string> all; long tried=0,noroom=0,done=0; unsigned long sig=1469598103934665603UL; // sig: fingerprint of settings, excluded list and parents
    { auto eat=[&](const string&z){ for(unsigned char ch:z)sig=(sig^ch)*1099511628211UL; sig=(sig^10)*1099511628211UL; }; for(int q=1;q<5;q++)eat(av[q]); std::set<string> x(excluded.begin(),excluded.end()); for(auto&z:x)eat(z); for(auto&z:level)eat(z); }
    // every parent in one chunk; a finished chunk is a file whose last line gives its counts
    for(size_t c=0;c*CHUNK<level.size();c++){ size_t lo=c*CHUNK,hi=std::min(level.size(),lo+CHUNK); string fn=name(n,c); std::ifstream old(fn);
      if(!old){ std::atomic<size_t> next{lo}; std::map<string,string> mine; std::mutex mu; long tr=0,no=0; vector<std::thread> th;
        for(int w=0;w<threads;w++)th.emplace_back([&]{ Worker W; Pat*q=new Pat; for(size_t i;(i=next++)<hi;){ read(level[i],*q); W.colour(*q,n-1,0); } delete q; std::lock_guard<std::mutex> g(mu); tr+=W.tried; no+=W.noroom; for(auto&z:W.found)mine.insert(z); });
        for(auto&t:th)t.join(); { std::ofstream o(fn+".tmp"); for(auto&z:mine)o<<z.first<<"\t"<<z.second<<"\n"; o<<"END "<<lo<<" "<<hi<<" "<<tr<<" "<<no<<" "<<sig<<"\n"; } std::rename((fn+".tmp").c_str(),fn.c_str()); old.close(); old.clear(); old.open(fn); }
      string l; bool end=false; while(getline(old,l)){ size_t t=l.find('\t'); if(t==string::npos){ long a,b,x,y; unsigned long g; if(sscanf(l.c_str(),"END %ld %ld %ld %ld %lu",&a,&b,&x,&y,&g)!=5||g!=sig||a!=(long)lo||b!=(long)hi){puts("damaged part file");return 2;} end=true; tried+=x; noroom+=y; done+=b-a; } else all.emplace(l.substr(0,t),l.substr(t+1)); }
      if(!end){puts("damaged part file");return 2;} }
    if(done!=(long)level.size()){puts("parents missing");return 2;}
    level.clear(); std::ofstream o(dir+"/list_n"+std::to_string(n)+".txt"); std::map<int,int> byk;
    for(auto&z:all){ level.push_back(z.second); o<<z.second<<"\n"; read(z.second,p); byk[kinds(p)]++; if(n==6)open6.insert(z.first); }
    if(n==6){useSix=true;exsizes.insert(6);} std::shuffle(level.begin(),level.end(),std::mt19937(n)); // fixed order, so that part files fit after a restart
    printf("n=%d parents %ld open: %zu (tried %ld, no room %ld)  by number of kinds:",n,done,level.size(),tried,noroom); for(auto&b:byk)printf(" %d:%d",b.first,b.second); puts(""); fflush(stdout);
    if(level.empty()){printf("COMPLETE: every set of %d points, not all on one line, has more than %d kinds\n",std::max(n,TARGET),T);return 0;} }
  puts("NOT EMPTY at the last size"); return 1; }
