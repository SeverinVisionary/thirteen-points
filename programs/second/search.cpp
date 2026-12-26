// One extension step, search side.  Rules: Lemmas 1, 2, 3, 8, 9 of the paper (L1, L2, L3, L8, L9 below).
// usage: search N|C t target K shard nshards parents.txt excluded.txt[,excluded2.txt...] [open6.txt] > children
//   target: we only want patterns that lie in a set of `target` points; K: largest number of points on a line (L8)
//   a child is dropped when it contains an excluded pattern (any size up to 6), has too many kinds, or breaks L1,L2,L3,L8,L9
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64; typedef unsigned char uc;
static int t,N,K; static bool convC; const int M=14,C=40;
struct P{int n=0,m=0; uc c[M][M]; vector<array<uc,4>> ty;}; // ty: a<=b<=c, flat
static uc T[C][C][C];                                        // 0 unknown 1 proper 2 flat (sorted index)
static inline uc& tt(int a,int b,int c){ if(a>b)swap(a,b); if(b>c)swap(b,c); if(a>b)swap(a,b); return T[a][b][c]; }
static P w;
static inline int fl(int i,int j,int k){ return tt(w.c[i][j],w.c[i][k],w.c[j][k])==2; }
// exact canonical string of the pattern on vertices id[0..k-1] : least row string over all orders, levelwise
static int ORD[M];
static string canon(const int*id,int k){ struct Q{uc o[M];uc nm[C];uc u;}; static thread_local vector<Q> A,B; A.clear(); Q z; memset(z.nm,255,C); z.u=0; A.push_back(z); string all;
  for(int l=0;l<k;l++){ B.clear(); string best; string row;
    for(auto&q:A) for(int x=0;x<k;x++){ bool in=false; for(int y=0;y<l;y++)in|=q.o[y]==x; if(in)continue; Q r=q; row.clear();
      for(int y=0;y<l;y++){int c=w.c[id[q.o[y]]][id[x]]; if(r.nm[c]==255)r.nm[c]=r.u++; row+=char('0'+r.nm[c]);}
      for(int y=0;y<l;y++)for(int y2=0;y2<y;y2++)row+=char('0'+fl(id[q.o[y]],id[q.o[y2]],id[x]));
      if(B.empty()||row<best){best=row;B.clear();} if(row==best){r.o[l]=x;B.push_back(r);} }
    all+=best; A.swap(B); }
  for(int l=0;l<k;l++)ORD[l]=id[A[0].o[l]]; return all; }
static string show(){ // in the order ORD of the last canon call: one line per class
  int ren[C];fill(ren,ren+C,-1);int k=0; string o=to_string(w.n); for(int j=1;j<w.n;j++)for(int i=0;i<j;i++){int c=w.c[ORD[i]][ORD[j]];if(ren[c]<0)ren[c]=k++;o+=' ';o+=to_string(ren[c]);}
  set<array<int,3>> F; for(int i=0;i<w.n;i++)for(int j=0;j<i;j++)for(int l=0;l<j;l++)if(fl(i,j,l)){array<int,3>a{ren[w.c[i][j]],ren[w.c[i][l]],ren[w.c[j][l]]};sort(a.begin(),a.end());F.insert(a);}
  o+=" |"; for(auto&a:F)o+=" "+to_string(a[0])+"."+to_string(a[1])+"."+to_string(a[2]); return o; }
static void clearT(){ memset(T,0,sizeof T); }
static void load(const string&l){ istringstream is(l); is>>w.n; w.m=0; for(int j=1;j<w.n;j++)for(int i=0;i<j;i++){int x;is>>x;w.c[i][j]=w.c[j][i]=x;w.m=max(w.m,x+1);} string q;is>>q; clearT();
  for(int i=0;i<w.n;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++)tt(w.c[i][j],w.c[i][k],w.c[j][k])=1;
  while(is>>q){int a,b,c;sscanf(q.c_str(),"%d.%d.%d",&a,&b,&c);tt(a,b,c)=2;} }
static unordered_set<string> EX,AL; // AL: all patterns of 6 points still open; a part of 6 points not on a line must be there
static bool sz[M]; static unordered_map<string,bool> memo[M];
static bool bad(const int*id,int k){ uc ren[C];memset(ren,255,C);uc u=0; string key; for(int i=1;i<k;i++)for(int j=0;j<i;j++){uc&c=ren[w.c[id[i]][id[j]]];if(c==255)c=u++;key+=char(c);}
  int bits=0,nb=0; for(int i=2;i<k;i++)for(int j=0;j<i;j++)for(int l=0;l<j;l++){bits=bits*2+fl(id[i],id[j],id[l]);if(++nb==7){key+=char(bits);bits=nb=0;}} key+=char(bits);
  auto&mm=memo[k]; auto it=mm.find(key); if(it!=mm.end())return it->second; bool b; string z=canon(id,k); if(k==6&&AL.size()){ bool line=true; for(int i=2;i<k;i++)line&=fl(id[0],id[1],id[i]); b=!line&&!AL.count(z); } else b=EX.count(z); if(mm.size()>8000000)mm.clear(); mm.emplace(key,b); return b; }
static long cut9=0;
static bool capacity(int cnt){ // L9: every pair needs target-2 further points
  int m=0; for(int i=0;i<w.n;i++)for(int j=0;j<i;j++)m=max(m,w.c[i][j]+1);
  static int cap[C],fc[C]; for(int a=0;a<m;a++)cap[a]=fc[a]=0;
  for(int a=0;a<m;a++)for(int b=a;b<m;b++)for(int c=b;c<m;c++){ int v=T[a][b][c]; if(!v)continue; int f=v==2?1:2; int*z=v==2?fc:cap;
    if(a==b&&b==c)z[a]+=f; else if(a==b){z[a]+=2*f;z[c]+=f;} else if(b==c){z[b]+=2*f;z[a]+=f;} else {z[a]+=2*f;z[b]+=2*f;z[c]+=2*f;} }
  int def=0; for(int a=0;a<m;a++){ int have=cap[a]+(convC?fc[a]:K-2); if(convC&&fc[a]>K-2)have=cap[a]+K-2; int d=N-2-have; if(d>0)def+=(d+3)/4; }
  return def<=3*(t-cnt); }
static unordered_set<string> seen; static long raw=0;
static int n,cnt;
static bool checks(int i){ // everything about the pair (n,i) with earlier vertices
  for(int x=0;x<i;x++){ int a=w.c[n][i],b=w.c[n][x],k=0,lim=fl(n,i,x)?1:2; for(int y=0;y<n;y++)if(y!=i&&y!=x&&w.c[y][i]==a&&w.c[y][x]==b)k++; if(k>=lim)return false; 
    k=0; for(int y=0;y<i;y++)if(w.c[y][n]==w.c[x][n]&&w.c[y][i]==w.c[x][i])k++; if(k>lim)return false;
    k=0; for(int y=0;y<=i;y++)if(y!=x&&w.c[y][n]==w.c[i][n]&&w.c[y][x]==w.c[i][x])k++; if(k>lim)return false; }
  uc on[M];int no=0; for(int x=0;x<i;x++)if(fl(n,i,x))on[no++]=x; if(no+2>K)return false;
  for(int x=0;x<i;x++)for(int y=0;y<x;y++){ int k=fl(n,i,x)+fl(n,i,y)+fl(n,x,y)+fl(i,x,y); if(k==2||k==3)return false; int a=w.c[n][i]; if(w.c[n][x]==a&&w.c[n][y]==a&&w.c[i][x]==a&&w.c[i][y]==a&&w.c[x][y]==a)return false; }
  int id[M]; id[0]=n;id[1]=i;
  if(sz[4])for(int x=0;x<i;x++)for(int y=0;y<x;y++){id[2]=x;id[3]=y;if(bad(id,4))return false;}
  if(sz[5])for(int x=0;x<i;x++)for(int y=0;y<x;y++)for(int z=0;z<y;z++){id[2]=x;id[3]=y;id[4]=z;if(bad(id,5))return false;}
  if(sz[6])for(int x=0;x<i;x++)for(int y=0;y<x;y++)for(int z=0;z<y;z++)for(int u=0;u<z;u++){id[2]=x;id[3]=y;id[4]=z;id[5]=u;if(bad(id,6))return false;}
  return true; }
static void rec(int i);
static void tri(int i,int j){ if(j==i){ if(checks(i))rec(i+1); return; }
  uc&q=tt(w.c[n][i],w.c[n][j],w.c[i][j]); if(q){tri(i,j+1);return;} bool eq=w.c[n][i]==w.c[n][j]&&w.c[n][j]==w.c[i][j];
  if(cnt<t){ q=1;cnt++;tri(i,j+1);cnt--; } if(!eq&&(!convC||cnt<t)){ q=2;cnt+=convC;tri(i,j+1);cnt-=convC; } q=0; }
static void rec(int i){ if(i==n){ w.n=n+1; raw++; if(!capacity(cnt)){cut9++;w.n=n;return;} int id[M];iota(id,id+M,0); if(seen.insert(canon(id,n+1)).second)puts(show().c_str()); w.n=n; return; }
  int m0=w.m; if(m0+1>=C){fputs("too many colours\n",stderr);exit(3);} for(int a=0;a<=m0;a++){ w.m=max(m0,a+1); w.c[n][i]=w.c[i][n]=a; tri(i,0); } w.m=m0; }
int main(int ac,char**av){ convC=av[1][0]=='C'; t=atoi(av[2]);N=atoi(av[3]);K=atoi(av[4]); int sh=atoi(av[5]),ns=atoi(av[6]); string l; int id[M];iota(id,id+M,0);
  { stringstream ss(av[8]); string f; while(getline(ss,f,',')){ ifstream in(f); while(getline(in,l))if(l.size()){load(l);sz[w.n]=true;EX.insert(canon(id,w.n));} } }
  if(ac>9){ ifstream in(av[9]); while(getline(in,l)){load(l);if(w.n!=6)return 2;sz[6]=true;AL.insert(canon(id,6));} if(AL.empty())return 2; }
  ifstream in(av[7]); long no=0,par=0; while(getline(in,l)){ if(no++%ns!=sh)continue; par++; load(l); n=w.n; cnt=0; for(auto&a:T)for(auto&b:a)for(uc v:b)if(v==1||(v==2&&convC))cnt++; rec(0); }
  fprintf(stderr,"%s t=%d N=%d K=%d parents=%ld raw=%ld cutL9=%ld out=%zu\n",av[1],t,N,K,par,raw,cut9,seen.size()); return 0; }
