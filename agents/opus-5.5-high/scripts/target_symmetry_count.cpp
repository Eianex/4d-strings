// Z4R classes for every order-4 element g = half turn x torus element, depth first by kinds of field.
// Input: n, s; for each kind: 4 targets, bits B that decide it (after the change of basis), nI, nJ, rows (b4, pair flag, n entries mod 4).  Output: least number of unbalanced classes among elements with the right Q, number that pass, examples.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cstdint>
using namespace std;
struct Row{int b,p,h;vector<int>x;uint32_t m;};
struct Sp{int t[4],B;vector<Row>a;};
int n,s;vector<Sp>S;vector<vector<int>>v0;long good=0,cap;uint32_t Z;long nodes=0;long reach[32];
void go(int k,uint32_t u,int lo){
  if(k==s){if(good<cap)printf("%u %u\n",Z,u);good++;return;}
  auto&q=S[k];int B=q.B;
  for(uint32_t w=0;w<(1u<<(B-lo));w++){uint32_t y=u|(w<<lo);nodes++;int d[4]={-q.t[0],-q.t[1],-q.t[2],-q.t[3]};int i=0;
    for(auto&r:q.a){int c=(v0[k][i++]+2*(__builtin_popcount(r.m&y)&1))&3;
      if(!r.p){if(r.h)d[(2-c)&3]--;else d[c]++;}
      else if(!(c&1)){int e=c/2;if(r.h){d[(2-e)&3]--;d[(4-e)&3]--;}else{d[e]++;d[e+2]++;}}}
    if(d[0]|d[1]|d[2]|d[3])continue;
    reach[k]++;go(k+1,y,B);}}
int main(int c,char**v){cap=atol(v[1]);if(scanf("%d %d",&n,&s)!=2)return 1;S.resize(s);
 for(auto&q:S){int k[2];for(int i=0;i<4;i++)if(scanf("%d",q.t+i)!=1)return 1;if(scanf("%d %d %d",&q.B,k,k+1)!=3)return 1;for(int h=0;h<2;h++)for(int i=0;i<k[h];i++){Row r;r.h=h;if(scanf("%d %d",&r.b,&r.p)!=2)return 1;r.m=0;r.x.resize(n);for(int j=0;j<n;j++){if(scanf("%d",&r.x[j])!=1)return 1;if(r.x[j]&1)r.m|=1u<<j;}q.a.push_back(r);}}
 long zs=0;v0.resize(s);
 for(Z=0;Z<(1u<<n);Z++){bool ok=true;
  for(int k=0;k<s&&ok;k++){auto&q=S[k];int odd=0,ei=0,sl=0;for(auto&r:q.a){int w=r.b+__builtin_popcount(r.m&Z);int sg=r.h?-1:1;if(r.p){if(w&1)ei+=sg;else sl+=2;}else if(w&1)odd+=sg;}
   if(ei||abs(odd-q.t[1]-q.t[3])>sl)ok=false;}
  if(!ok)continue;zs++;
  for(int k=0;k<s;k++){v0[k].clear();for(auto&r:S[k].a){int w=r.b;for(int j=0;j<n;j++)if(Z>>j&1)w+=r.x[j];v0[k].push_back(w&3);}}
  go(0,0,0);}
 fprintf(stderr,"%ld %ld",zs,good);for(int k=0;k<s;k++)fprintf(stderr," %ld",reach[k]);fprintf(stderr,"\n");}
