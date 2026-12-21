#include "opus_b46_su9_neutral_g5_assignment_dag.hpp"
#include <array>
#include <quadmath.h>
#include <cassert>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <unordered_map>
#include <vector>

// The driver supplies shared-exponent dyadic centers with a verified
// relative error bound. This engine uses 113-bit-significand binary128, sums
// down the enumeration tree, and returns exact dyadics, including a positive
// sum of the computed absolute term sizes. The driver applies the error bound.
using I = uint64_t;
using Wide = unsigned __int128;
using Real = __float128;
struct Z { Real a,b; };
Z mul(Z x, Z y) { return {x.a*y.a-x.b*y.b,x.a*y.b+x.b*y.a}; }
Z add(Z x, Z y) { return {x.a+y.a,x.b+y.b}; }
Wide from_words(I h,I l) { return (Wide(h)<<64)|l; }
Real component(int sign,I hi,I lo,int e) {
    assert(sign>=-1 && sign<=1 && hi < (I(1)<<48));
    assert(sign ? (hi || lo) : !(hi || lo));
    return sign*ldexpq(static_cast<Real>(from_words(hi,lo)),e);
}
Z zin() {
    int a,b,e; I ha,la,hb,lb;
    std::cin>>a>>ha>>la>>b>>hb>>lb>>e;
    assert(std::cin && (a || b));
    assert(-194<=e && e<=64);
    return {component(a,ha,la,e),component(b,hb,lb,e)};
}
void exact_out(Real x) {
    assert(finiteq(x));
    if(x==0){ std::cout<<" 0 0 0 0"; return; }
    int e;
    Real a=frexpq(fabsq(x),&e);
    Wide m=static_cast<Wide>(ldexpq(a,113));
    std::cout<<' '<<(x<0 ? -1 : 1)<<' '<<I(m>>64)<<' '<<I(m)<<' '<<e-113;
}
using dot_w18::Key;
using dot_w18::AssignmentDAG;
struct Option {Key v; Z c;};
std::vector<std::vector<Option>> vertex;
Z weight[18][18][8][8]{};
int choices[18]{};
struct Sum { Z v; Real size; };
I leaves=0;
Sum run(const AssignmentDAG& dag, int j, AssignmentDAG::Id id, Z c) {
    if(j==18) {
        assert(id==1);
        ++leaves;
        return {c,fabsq(c.a)+fabsq(c.b)};
    }
    Sum sum{{0,0},0};
    for(unsigned a=0;a<vertex[j].size();++a) {
        const auto& t=vertex[j][a];
        auto child_id=dag.get(j,id).children[a];
        if(!child_id) continue;
        Z m=mul(c,t.c);
        for(int i=0;i<j;++i) m=mul(m,weight[i][j][choices[i]][a]);
        choices[j]=static_cast<int>(a);
        const Sum child=run(dag,j+1,child_id,m);
        sum.v=add(sum.v,child.v);
        sum.size+=child.size;
    }
    return sum;
}
int main() {
    static_assert(FLT_RADIX==2 && FLT128_MANT_DIG==113 && FLT128_MAX_EXP==16384
                  && FLT128_MIN_EXP==-16381);
    if(std::fesetround(FE_TONEAREST)!=0 || std::fegetround()!=FE_TONEAREST) return 2;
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
            opt.c=zin();
        }
    }
    int ns; std::cin>>ns;
    AssignmentDAG dag(vertex,target);
    I num=dag.paths();
    for(int s=0;s<ns;++s) {
        for(int i=0;i<n;++i) for(int j=i+1;j<n;++j)
            for(unsigned a=0;a<vertex[i].size();++a)
                for(unsigned b=0;b<vertex[j].size();++b)
                    weight[i][j][a][b]=zin();
        leaves=0;
        Sum sum=run(dag,0,dag.start(),{1,0});
        assert(leaves==num);
        std::cout<<num;
        exact_out(sum.v.a); exact_out(sum.v.b); exact_out(sum.size);
        std::cout<<std::endl;
    }
}
