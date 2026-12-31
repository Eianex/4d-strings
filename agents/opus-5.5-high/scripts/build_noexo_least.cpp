// build-noexo: usage: least TABLES MOTHERS N;  MOTHERS = output of build_noexo_pairs.py mothers.  Output: number i j k phase.   Build: g++ -O3 -march=native
// least number of left vectors of norm 2 in the b != 0 sectors, for the mothers with N net families; prints the best 'most' per count
#include <cstdio>
#include <vector>
#include <fstream>
#include <array>
#include <map>
#include <set>
using namespace std;
struct U{int n,p,c;}; struct D{int i,v,x,w,fl; vector<U> s[6][3];};
typedef array<array<int,36>,73> T;
int main(int c,char**a){ ifstream f(a[1]),h(a[2]); int fam=atoi(a[3]); int n,nt; if(!(f>>n>>nt)) return 1; vector<vector<D>> P(nt); int ng[2];
 for(int t=0;t<nt;t++){int k; f>>k>>ng[t]; P[t].resize(k); for(auto&d:P[t]){f>>d.i>>d.v>>d.x>>d.w>>d.fl; for(int q=0;q<6;q++)for(int g=0;g<ng[t];g++){int m;f>>m; d.s[q][g].resize(m); for(auto&p:d.s[q][g])f>>p.n>>p.p>>p.c;}}}
 set<array<int,3>> M; int i,j,k,b,N; map<pair<int,int>,vector<int>> K; while(h>>i>>j>>k>>b>>N) if(b==0&&N==fam) K[{i,j}].push_back(k);
 vector<vector<int>> e8(27),e6(139); for(int x=0;x<(int)P[0].size();x++) e8[P[0][x].i].push_back(x); for(int x=0;x<(int)P[1].size();x++) e6[P[1][x].i].push_back(x);
 map<int,long> H; map<int,int> pr; long lv=0;
 for(auto&m:K) for(int i:e8[m.first.first]){auto&A=P[0][i]; if(!A.fl)continue; for(int j:e8[m.first.second]){auto&B=P[0][j]; T S[6]; bool ready=false;
  for(int kk:m.second) for(int k:e6[kk]){auto&C=P[1][k]; int V=A.v+B.v+C.v,X=A.x+B.x+C.x,W=A.w+B.w+C.w; if((3*V)%36||(6*X)%36||(n*W)%72||W%2) continue; lv++;
   if(!ready){ready=true; for(int q=0;q<6;q++){for(auto&r:S[q])r.fill(0); for(auto&u:A.s[q][0])for(auto&v:B.s[q][0]) if(u.n+v.n<=72) S[q][u.n+v.n][(u.p+v.p)%36]+=u.c*v.c;}}
   for(int z=0;z<n;z++){int t=X+36*z/n,tot=0; for(int q=0;q<6;q++){int want=((W/2+q*t)%36+36)%36; for(int g=0;g<3;g++){if((q==0||q==3)&&g)continue; for(auto&u:C.s[q][g]) tot+=u.c*S[q][72-u.n][((want-u.p)%36+36)%36];}}
    H[tot]++; if(pr[tot]++<3000&&tot<=(H.begin()->first)+40) printf("%d %d %d %d %d\n",tot,i,j,k,z);} }}}
 fprintf(stderr,"families %d, strings %ld:",fam,lv*n); int q=0; for(auto&x:H) if(q++<14) fprintf(stderr," %d:%ld",x.first,x.second); fprintf(stderr,"\n");}
