// build-noexo: V of order six and a step W of order n on E8 + E8 + E6: all pairs whose b = 1 sectors have no left vector of norm 2 after the W projection.
// Usage: lines TABLES BLOCK;  tables of build_noexo_pairs.py export;  BLOCK = 0: our forces in the first E8, 1: in E6.  Output: i j k phase.   Build: g++ -O3 -march=native
#include <cstdio>
#include <vector>
#include <fstream>
#include <array>
using namespace std;
struct D{int i,v,x,w,fl; vector<pair<int,int>> s[6][3];};
typedef array<array<bool,36>,73> T;
int main(int c,char**a){ ifstream f(a[1]); int xb=atoi(a[2]); int n,nt; if(!(f>>n>>nt)) return 1; vector<vector<D>> P(nt); int ng[2];
 for(int t=0;t<nt;t++){int k; f>>k>>ng[t]; P[t].resize(k); for(auto&d:P[t]){f>>d.i>>d.v>>d.x>>d.w>>d.fl; for(int q=0;q<6;q++)for(int g=0;g<ng[t];g++){int m;f>>m; d.s[q][g].resize(m); for(auto&p:d.s[q][g]){int cn; f>>p.first>>p.second>>cn;}}}}
 long lv=0,ok=0,hist[6]={0};
 int N0=P[0].size(),N1=P[1].size();
 for(int i=0;i<N0;i++){ auto&A=P[0][i]; if(xb==0&&!A.fl)continue; for(int j=(xb==0?0:i);j<N0;j++){auto&B=P[0][j];
   T S[6]; bool have[6]={0};
   auto sum=[&](int q){ for(auto&r:S[q])r.fill(false); for(auto&u:A.s[q][0])for(auto&v:B.s[q][0]) if(u.first+v.first<=72) S[q][u.first+v.first][(u.second+v.second)%36]=true; have[q]=true;};
   for(int k=0;k<N1;k++){auto&C=P[1][k]; if(xb==1&&!C.fl)continue;
     int V=A.v+B.v+C.v,X=A.x+B.x+C.x,W=A.w+B.w+C.w;       // units 1/36
     if((3*V)%36||(6*X)%36||(n*W)%72) continue; lv++;
     auto empty=[&](int q,int t){ if(!have[q])sum(q); int want=((W/2+q*t)%36+36)%36; if(W%2) return false; for(int g=0;g<3;g++)for(auto&u:C.s[q][g]){ if((q==0||q==3)&&g) continue; if(S[q][72-u.first][((want-u.second)%36+36)%36]) return false;} return true;};
     if(!empty(0,0)) continue; hist[0]++;
     for(int z=0;z<n;z++){ int t=X+36*z/n; bool g=true; int q=1; for(;q<6&&g;q++) g=empty(q,t); if(g){ok++; printf("%d %d %d %d\n",i,j,k,z);} else if(q>2) hist[q-2]++; }
   }}}
 fprintf(stderr,"level matched %ld, W sector empty %ld, then theta empty %ld, theta2 %ld, theta3 %ld, all empty %ld\n",lv,hist[0],hist[1]+hist[2]+hist[3]+hist[4]+ok,hist[2]+hist[3]+hist[4]+ok,hist[3]+hist[4]+ok,ok);}
