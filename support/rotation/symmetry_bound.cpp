// Exact outer approximation for 13 points with order-two or order-three symmetry.
// Compile with C++17. All coordinates are integers over a fixed denominator.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using integer = int64_t;
constexpr integer D=3LL*(1<<20);
struct P {integer x,y;};
using Poly=vector<P>;
integer det(P a,P b,P c) {return (b.x-a.x)*(c.y-a.y)-(b.y-a.y)*(c.x-a.x);}
P mid(P a,P b) {
    if ((a.x+b.x)%2 || (a.y+b.y)%2) throw runtime_error("Mesh exhausted");
    return {(a.x+b.x)/2,(a.y+b.y)/2};
}
struct Cell {
    vector<Poly> orbits; int level; vector<int> children;
    integer lowHeight=0,highHeight=0,maxOffset=0,minGap=0;
};
struct Search {
    int group,depth;
    integer threshold;
    vector<Cell> cells;
    unordered_map<uint64_t,bool> pairs;
    unordered_map<int,bool> ones;
    using Triple=array<int,3>;
    map<vector<int>,vector<Triple>> patterns;
    integer nodes=0,rejected=0,open=0;
    integer local=0;
    vector<array<P,4>> templates;
    integer localRad=0,localDen=1;
    int deepest=0;
    string path;
    chrono::steady_clock::time_point next;
    Search(int g,int dep,integer num,integer den,string p):group(g),depth(dep),path(p) {
        threshold=(num*D*D+den-1)/den;
        next=chrono::steady_clock::now()+chrono::seconds(20);
    }
    int add(Poly poly,bool fixed,int level) {
        Cell cell={{poly},level,{}};
        cell.lowHeight=2*D;
        for(P p:poly){
            cell.lowHeight=min(cell.lowHeight,p.x+p.y);
            cell.highHeight=max(cell.highHeight,p.x+p.y);
            cell.maxOffset=max(cell.maxOffset,abs(p.x-p.y));
        }
        if(!fixed)cell.minGap=(threshold-1)/max<integer>(1,cell.maxOffset);
        if (!fixed) for(int r=1;r<group;r++){
            for(auto &p:poly){
                if (group==3) p={D-p.x-p.y,p.x};
                else p={p.y,p.x};
            }
            cell.orbits.push_back(poly);
        }
        cells.push_back(cell);
        return int(cells.size()-1);
    }
    vector<int> split(int id) {
        if(!cells[id].children.empty())return cells[id].children;
        auto poly=cells[id].orbits[0];
        bool fixed=cells[id].orbits.size()==1;
        int level=cells[id].level+1;
        vector<int> out;
        if(poly.size()==2) {
            auto m=mid(poly[0],poly[1]);
            out={add({poly[0],m},fixed,level),add({m,poly[1]},fixed,level)};
        } else {
            auto a=poly[0],b=poly[1],c=poly[2];
            auto u=mid(a,b),v=mid(b,c),w=mid(c,a);
            out={add({a,u,w},fixed,level),add({u,b,v},fixed,level),
                 add({w,v,c},fixed,level),add({u,v,w},fixed,level)};
        }
        cells[id].children=out;
        return out;
    }
    const vector<Triple>& restrictions(const vector<int>& ns) {
        auto hit=patterns.find(ns);
        if(hit!=patterns.end())return hit->second;
        vector<int> points;
        for(int k=0;k<int(ns.size());k++)for(int r=0;r<ns[k];r++)points.push_back(4*k+r);
        set<Triple> unique;
        for(int i=0;i<int(points.size());i++) for(int j=0;j<i;j++) for(int k=0;k<j;k++){
            Triple t={points[k],points[j],points[i]};
            int mask=0;
            for(auto a:t)mask|=1<<(a/4);
            if(mask!=(1<<ns.size())-1)continue;
            Triple least=t;
            for(int step=1;step<group;step++){
                Triple q=t;
                for(auto &a:q)a=4*(a/4)+((a%4+step)%ns[a/4]);
                sort(q.begin(),q.end());least=min(least,q);
            }
            unique.insert(least);
        }
        auto ins=patterns.emplace(ns,vector<Triple>(unique.begin(),unique.end()));
        return ins.first->second;
    }
    bool valid(const vector<int>& ids) {
        vector<int> ns;
        for(int id:ids)ns.push_back(int(cells[id].orbits.size()));
        for(auto t:restrictions(ns)){
            const auto &a=cells[ids[t[0]/4]].orbits[t[0]%4];
            const auto &b=cells[ids[t[1]/4]].orbits[t[1]%4];
            const auto &c=cells[ids[t[2]/4]].orbits[t[2]%4];
            bool possible=false;
            for(auto u:a){for(auto v:b){for(auto w:c){
                if(abs(det(u,v,w))>=threshold){possible=true;break;}
            }if(possible)break;}if(possible)break;}
            if(!possible)return false;
        }
        return true;
    }
    bool unary(int i) {
        auto it=ones.find(i);
        if(it!=ones.end())return it->second;
        return ones[i]=valid({i});
    }
    bool paired(int i,int j) {
        if(i>j)swap(i,j);
        uint64_t key=(uint64_t(i)<<32)|uint32_t(j);
        auto it=pairs.find(key);
        if(it!=pairs.end())return it->second;
        bool good=true;
        if(group==2){
            const auto &a=cells[i],&b=cells[j];
            integer span=max(a.highHeight-b.lowHeight,b.highHeight-a.lowHeight);
            good=span>=max(a.minGap,b.minGap);
        }
        good=good && valid({i,j});
        if(pairs.size()>1800000)pairs.clear();
        pairs[key]=good;
        return good;
    }
    bool compatible(int i,const vector<int>& used){
        if(!unary(i))return false;
        for(int j:used)if(!paired(i,j))return false;
        for(int a=0;a<int(used.size());a++)for(int b=0;b<a;b++)
            if(!valid({i,used[a],used[b]}))return false;
        return true;
    }
    bool heights(const vector<int>& ids){
        // Any two non-axial orbits have both pair-based area constraints.
        // For ordered heights in a subinterval, each consecutive gap is at
        // least the maximum of its endpoint weights. The sum is at least
        // the sum of all endpoint weights except the smallest (root at one
        // point of minimum weight and charge each edge to its child).
        for(int i:ids)for(int j:ids){
            integer lo=cells[i].lowHeight,hi=cells[j].highHeight;
            if(lo>hi)continue;
            integer sum=0,small=numeric_limits<integer>::max();int n=0;
            for(int k:ids){
                const auto &a=cells[k];
                if(a.lowHeight>=lo && a.highHeight<=hi){
                    ++n;sum+=a.minGap;small=min(small,a.minGap);
                }
            }
            if(n>=2 && sum-small>hi-lo)return false;
        }
        return true;
    }
    bool inside_local(const vector<int>& ids){
        if(templates.empty())return false;
        for(const auto &model:templates){
            int covered=0;
            for(int i:ids){
                if(cells[i].orbits.size()==1)continue;
                for(int j=0;j<4;j++){
                    bool inside=true;
                    for(auto p:cells[i].orbits[0]){
                        if(abs(p.x*localDen-D*model[j].x)>D*localRad ||
                           abs(p.y*localDen-D*model[j].y)>D*localRad){inside=false;break;}
                    }
                    if(inside){covered|=1<<j;break;}
                }
            }
            if(covered==15)return true;
        }
        return false;
    }
    void report(bool done) {
        ofstream f(path);
        f<<"{\"group\":"<<group<<",\"denominator\":"<<D<<",\"integer_cutoff\":"<<threshold
         <<",\"nodes\":"<<nodes<<",\"rejected_children\":"<<rejected<<",\"unresolved\":"<<open
         <<",\"deepest\":"<<deepest<<",\"local\":"<<local<<",\"complete\":"<<(done?"true":"false")<<"}\n";
    }
    void descend(vector<int> all){
        ++nodes;
        if(group==2 && !heights(all)){++rejected;return;}
        if(!templates.empty() && inside_local(all)){++local;return;}
        if((nodes%512)==0 && chrono::steady_clock::now()>next){
            report(false);next=chrono::steady_clock::now()+chrono::seconds(20);
        }
        // Split a coarsest variable. A fixed centroid is a singleton.
        int pos=-1;
        for(int k=0;k<int(all.size());k++){
            if(cells[all[k]].orbits[0].size()==1)continue;
            if(pos<0 || cells[all[k]].level<cells[all[pos]].level)pos=k;
        }
        const int id=all[pos],level=cells[id].level;
        deepest=max(deepest,level);
        if(level>=depth){++open;return;}
        int reps=int(count(all.begin(),all.end(),id));
        all.erase(remove(all.begin(),all.end(),id),all.end());
        auto children=split(id);
        extend(all,children,reps,0);
    }
    void extend(vector<int>& used,const vector<int>& options,int reps,int first) {
        if(!reps){descend(used);return;}
        for(int k=first;k<int(options.size());k++){
            if(!compatible(options[k],used)){++rejected;continue;}
            used.push_back(options[k]);
            extend(used,options,reps-1,k);
            used.pop_back();
        }
    }
    void run(){
        vector<int> initial;
        if(group==3){
            int o=add({{D/3,D/3}},true,0);
            int v=add({{0,0},{D,0},{D/3,D/3}},false,0);
            initial={o,v,v,v,v};
        }else{
            int h=add({{0,0},{D/2,D/2}},true,0);
            int v=add({{0,0},{D,0},{D/2,D/2}},false,0);
            initial={h,v,v,v,v,v,v};
        }
        descend(initial);report(true);
    }
};
int main(int argc,char** argv){
    if(argc!=6 && argc!=7)return 2;
    int g=stoi(argv[1]),d=stoi(argv[2]);
    integer n=stoll(argv[3]),q=stoll(argv[4]);
    if((g!=2 && g!=3)||d<0||d>18||n<=0||q<=0||n>900000)return 2;
    Search engine(g,d,n,q,argv[5]);
    if(argc==7){
        if(g!=3)return 2;
        std::ifstream in(argv[6]);
        array<P,4> a,b;
        if(!(in>>engine.localDen>>engine.localRad))return 2;
        if(engine.localDen<1 || engine.localDen>1000000000 || engine.localRad<=0)return 2;
        for(int i=0;i<4;i++){
            if(!(in>>a[i].x>>a[i].y))return 2;
            b[i]={engine.localDen-a[i].x-a[i].y,a[i].y};
        }
        engine.templates={a,b};
    }
    engine.run();
}
