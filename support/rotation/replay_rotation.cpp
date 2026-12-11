// Independent certificate replay for cyclic symmetry. The four representatives
// are bisected along a longest edge, in level order. Coordinates are integral
// barycentric triples. No search code or floating-point library is used.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using I=std::int64_t;
using B=std::array<I,3>;
using T=std::array<B,3>;
using O=std::array<T,3>;
using Four=std::array<int,4>;
const I D=3LL*(1<<24);
I cutoff;
struct Region {O faces;int level;std::array<int,2> sons={-1,-1};};
std::vector<Region> mesh;
std::unordered_map<std::uint64_t,bool> cache;
const T centroid={B{D/3,D/3,D/3},B{D/3,D/3,D/3},B{D/3,D/3,D/3}};

int make(T t,int level){
    O o;
    for(int i=0;i<3;i++){
        o[i]=t;
        for(auto& v:t)std::rotate(v.begin(),v.begin()+1,v.end());
    }
    mesh.push_back({o,level});return int(mesh.size()-1);
}
std::array<int,2> halve(int n){
    if(mesh[n].sons[0]>=0)return mesh[n].sons;
    T t=mesh[n].faces[0];
    I best=-1;int side=0;
    for(int i=0;i<3;i++){
        I sq=0;
        for(int h=0;h<3;h++){I d=t[i][h]-t[(i+1)%3][h];sq+=d*d;}
        if(sq>best){side=i;best=sq;}
    }
    int j=(side+1)%3;
    B m;
    for(int h=0;h<3;h++){
        I s=t[side][h]+t[j][h];if(s%2)throw std::runtime_error("mesh overflow");
        m[h]=s/2;
    }
    int level=mesh[n].level+1;
    T a=t,b=t;a[side]=m;b[j]=m;
    int k=make(a,level),l=make(b,level);
    return mesh[n].sons={k,l};
}
bool allows(const T& a,const T& b,const T& c){
    for(const B& x:a)for(const B& y:b)for(const B& z:c){
        // Shoelace expansion in the last two barycentric coordinates.
        I area=x[1]*(y[2]-z[2])+y[1]*(z[2]-x[2])+z[1]*(x[2]-y[2]);
        if(std::abs(area)>=cutoff)return true;
    }
    return false;
}
bool one(int n){
    const O& a=mesh[n].faces;
    return allows(a[0],a[1],a[2]) && allows(centroid,a[0],a[1]);
}
bool pair_ok(int u,int v){
    if(u>v)std::swap(u,v);
    auto key=(std::uint64_t(u)<<32)|std::uint32_t(v);
    auto hit=cache.find(key);if(hit!=cache.end())return hit->second;
    const O& a=mesh[u].faces; const O& b=mesh[v].faces;
    bool ok=true;
    for(int i=0;i<3 && ok;i++){
        ok=allows(centroid,a[0],b[i]) && allows(a[0],a[1],b[i])
           && allows(b[0],b[1],a[i]);
    }
    if(cache.size()>1500000)cache.clear();
    cache[key]=ok;
    return ok;
}
bool three(int a,int b,int c){
    const O &p=mesh[a].faces,&q=mesh[b].faces,&r=mesh[c].faces;
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)
        if(!allows(p[0],q[i],r[j]))return false;
    return true;
}
I visits=0,remaining=0;
I excised=0,local_den=1,local_rad=0;
std::array<std::array<std::array<I,2>,4>,2> near_model;
int greatest=0,limit;
std::string out;
void write(bool finished){
    std::ofstream f(out);
    f<<"{\"visits\":"<<visits<<",\"unresolved\":"<<remaining
     <<",\"smallest_cell_level\":"<<greatest<<",\"local\":"<<excised
     <<",\"complete\":"<<(finished?"true":"false")<<"}\n";
}
bool matched(const Four& ids){
    if(!local_rad)return false;
    for(const auto& model:near_model){
        std::array<int,4> used{};
        for(int k:ids){
            for(int j=0;j<4;j++){
                bool ok=true;
                for(const B& b:mesh[k].faces[0])
                    for(int l=0;l<2;l++)
                        if(std::abs(b[l+1]*local_den-D*model[j][l])>D*local_rad)ok=false;
                if(ok){++used[j];break;}
            }
        }
        if(std::all_of(used.begin(),used.end(),[](int n){return n==1;}))return true;
    }
    return false;
}
void explore(Four f){
    if((++visits%5000000)==0)write(false);
    if(matched(f)){++excised;return;}
    int at=0;
    for(int r=1;r<4;r++)if(mesh[f[r]].level<mesh[f[at]].level)at=r;
    if(mesh[f[at]].level>=limit){remaining++;return;}
    greatest=std::max(greatest,mesh[f[at]].level);
    auto next=halve(f[at]);
    // For identical parent cells at the same level enumerate child multisets.
    std::vector<int> same,other;
    for(int k=0;k<4;k++)(f[k]==f[at]?same:other).push_back(k);
    for(int left=0;left<=int(same.size());left++){
        auto g=f; bool ok=true;
        for(int j=0;j<int(same.size());j++)g[same[j]]=next[j<left?0:1];
        for(int j=0;j<int(same.size()) && ok;j++){
            int u=g[same[j]];
            ok=one(u);
            std::vector<int> prior=other;
            prior.insert(prior.end(),same.begin(),same.begin()+j);
            for(int b=0;b<int(prior.size()) && ok;b++){
                ok=pair_ok(u,g[prior[b]]);
                for(int c=0;c<b && ok;c++)ok=three(u,g[prior[b]],g[prior[c]]);
            }
        }
        if(ok)explore(g);
    }
}
int main(int argc,char** argv){
    if(argc!=5 && argc!=6)return 2;
    I n=std::stoll(argv[1]),d=std::stoll(argv[2]);limit=std::stoi(argv[3]);out=argv[4];
    if(n<=0||n>900000||d<=0||d>10000000||n>=d||limit>40||limit<1)return 2;
    cutoff=(D*D/d)*n+((D*D%d)*n+d-1)/d;
    if(argc==6){
        std::ifstream in(argv[5]);
        if(!(in>>local_den>>local_rad) || local_den<1 || local_den>1000000000 || local_rad<=0)return 2;
        for(int j=0;j<4;j++){
            auto& p=near_model[0][j];
            if(!(in>>p[0]>>p[1]))return 2;
            near_model[1][j]={local_den-p[0]-p[1],p[1]};
        }
    }
    make(T{B{D,0,0},B{0,D,0},B{D/3,D/3,D/3}},0);
    explore(Four{0,0,0,0});write(true);
}
