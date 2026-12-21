#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>

using I = uint64_t;
struct Key {
    std::array<int,9> a;
    bool operator==(const Key& k) const { return a == k.a; }
};
struct Hash {
    size_t operator()(const Key& k) const {
        size_t h=0;
        for(int x:k.a) h=(h*0x9E3779B97F4A7C15ULL)^size_t(x+128);
        return h;
    }
};
struct Option {Key v; I c;};
I P=0;
std::vector<std::vector<Option>> vertex;
std::vector<std::unordered_map<Key,I,Hash>> count_memo;
I weight[18][18][8][8]{};
int choices[18]{};
bool advance(Key &delta, const Option& t) {
    for(int j=0;j<9;++j) delta.a[j]-=t.v.a[j];
    return delta.a[0]>=0 && delta.a[1]>=0 && delta.a[2]>=0;
}
I count(int j, Key k) {
    if(j==18) return k==Key{};
    auto& m=count_memo[j];
    if(auto it=m.find(k); it!=m.end()) return it->second;
    I out=0;
    for(const auto& t:vertex[j]) {
        Key d=k;
        if(advance(d,t)) out+=count(j+1,d);
    }
    m.emplace(k,out);
    return out;
}
I sum=0, leaves=0;
void run(int j, Key k, I c) {
    if(j==18) {
        assert(k==Key{});
        ++leaves; sum=(sum+c)%P; return;
    }
    for(unsigned a=0;a<vertex[j].size();++a) {
        const auto& t=vertex[j][a];
        Key d=k;
        if(!advance(d,t) || !count(j+1,d)) continue;
        I m=c*t.c%P;
        for(int i=0;i<j;++i) m=m*weight[i][j][choices[i]][a]%P;
        choices[j]=static_cast<int>(a);
        run(j+1,d,m);
    }
}
int main() {
    Key target{};
    int n=0;
    std::cin>>P>>n;
    assert(P>1 && P<(1ULL<<31) && n==18);
    vertex.resize(n); count_memo.resize(n);
    for(int& x:target.a) std::cin>>x;
    for(auto& row:vertex) {
        int p=0; std::cin>>p;
        assert(p>0 && p<=8);
        row.resize(p);
        for(auto& opt:row) {
            for(int& x:opt.v.a) std::cin>>x;
            std::cin>>opt.c;
        }
    }
    for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)
        for(unsigned a=0;a<vertex[i].size();++a)for(unsigned b=0;b<vertex[j].size();++b)
            std::cin>>weight[i][j][a][b];
    I num=count(0,target);
    run(0,target,1);
    assert(leaves==num);
    std::cout << num << ' ' << sum << '\n';
}
