#include "opus_b46_su9_neutral_g5_assignment_dag.hpp"
#include <iostream>
using dot_w18::Key;
using dot_w18::AssignmentDAG;
struct Opt{Key v;unsigned x;};
std::vector<std::vector<Opt>> opts;
unsigned edge[18][18][8][8]{},path[18]{};
uint64_t total[12]{};
void go(const AssignmentDAG& g,unsigned n,AssignmentDAG::Id id,unsigned phase){
 if(n==18){assert(id==1);++total[phase%12];return;}
 for(unsigned k=0;k<opts[n].size();++k)if(auto next=g.get(n,id).children[k]){
  unsigned u=phase+opts[n][k].x;
  for(unsigned j=0;j<n;++j)u+=edge[j][n][path[j]][k];
  path[n]=k;
  go(g,n+1,next,u%12);
 }
}
int main(){
 int n;std::cin>>n;assert(n==18);
 Key t{};
 for(auto& x:t.a)std::cin>>x;
 for(int i=0;i<n;++i){
  int c;std::cin>>c;assert(c>0&&c<=8);
  std::vector<Opt> a(c);
  for(auto& o:a){for(auto& x:o.v.a)std::cin>>x; std::cin>>o.x;assert(o.x<12);}
  opts.push_back(a);
 }
 for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)for(unsigned a=0;a<opts[i].size();++a)for(unsigned b=0;b<opts[j].size();++b){
  auto& x=edge[i][j][a][b];std::cin>>x;assert(x==0||x==6);
 }
 AssignmentDAG g(opts,t);go(g,0,g.start(),0);
 uint64_t count=0;for(auto u:total){count+=u;std::cout<<u<<' ';}std::cout<<'\n';assert(count==g.paths()&&count==3110400);
}
