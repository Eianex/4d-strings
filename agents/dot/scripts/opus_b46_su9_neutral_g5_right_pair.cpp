#include "opus_b46_su9_neutral_g5_assignment_dag.hpp"
#include <array>
#include <complex>
#include <iomanip>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string_view>
#include <unordered_map>
#include <vector>

using I = uint64_t;
using Z=std::complex<double>;
using dot_w18::Key;
using dot_w18::AssignmentDAG;
struct Option {Key v; Z c; unsigned bit;};
std::vector<std::vector<Option>> vertex;
Z weight[18][18][8][8]{};
int choices[18]{};
I leaves=0;
bool projected=false;
Z sum[4096]{}, comp[4096]{};
I nmask[4096]{};
void run(const AssignmentDAG& dag, int j, AssignmentDAG::Id id, Z c, unsigned mask=0) {
    if(j==18) {
        assert(id==1);
        ++leaves;
        if(projected) assert(__builtin_popcount(mask)==8);
        ++nmask[mask];
        Z y=c-comp[mask]; Z t=sum[mask]+y;
        comp[mask]=(t-sum[mask])-y; sum[mask]=t; return;
    }
    for(unsigned a=0;a<vertex[j].size();++a) {
        const auto& t=vertex[j][a];
        auto child_id=dag.get(j,id).children[a];
        if(!child_id) continue;
        Z m=c*t.c;
        for(int i=0;i<j;++i) m=m*weight[i][j][choices[i]][a];
        choices[j]=static_cast<int>(a);
        run(dag,j+1,child_id,m,mask|t.bit);
    }
}
int main(int argc, char **argv) {
    projected=argc==2 && std::string_view(argv[1])=="--axial";
    assert(argc==1 || projected);
    Key target{};
    int n=0;
    std::ios::sync_with_stdio(false);
    std::cin>>n;
    assert(n==18);
    vertex.resize(n);
    for(int& x:target.a) std::cin>>x;
    for(auto& row:vertex) {
        int p=0; std::cin>>p;
        assert(p>0 && p<=8);
        row.resize(p);
        for(auto& opt:row) {
            for(int& x:opt.v.a) std::cin>>x;
            double re,im; std::cin>>re>>im; opt.c={re,im};
            opt.bit=0;
            if(projected) std::cin>>opt.bit;
            assert(opt.bit < 4096 && (opt.bit==0 || __builtin_popcount(opt.bit)==1));
        }
    }
    int ns; std::cin>>ns;
    AssignmentDAG dag(vertex,target);
    I num=dag.paths();
    for(int s=0;s<ns;++s) {
        for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)
            for(unsigned a=0;a<vertex[i].size();++a)for(unsigned b=0;b<vertex[j].size();++b) {
                double re,im; std::cin>>re>>im; weight[i][j][a][b]={re,im};
            }
        leaves=0;
        for(int i=0;i<4096;++i) {sum[i]=comp[i]=0; nmask[i]=0;}
        run(dag,0,dag.start(),1);
        assert(leaves==num);
        std::cout << num << ' ' << std::setprecision(17);
        if(projected) {
            unsigned k=0;
            for(I n:nmask) if(n) ++k;
            std::cout << k;
            for(unsigned i=0;i<4096;++i) if(nmask[i]) {
                std::cout << ' ' << i << ' ' << nmask[i] << ' '
                    << sum[i].real() << ' ' << sum[i].imag();
            }
            std::cout << std::endl;
        } else {
            std::cout << sum[0].real() << ' ' << sum[0].imag() << std::endl;
        }
    }
}
