// Independent interval verifier in ordered height and transverse offset.
// All boxes enclose real configurations. Grid rounding is always outward.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
using I=std::int64_t;
#ifdef SHARP_MIRROR
constexpr int D=1<<21;
constexpr I area_num=104233, area_den=4000000;
#else
constexpr int D=1<<23;
constexpr I area_num=531, area_den=20000;
#endif
constexpr I bound_num=area_num*I(D)*D;
constexpr I both_floor=2*bound_num/area_den, both_ceil=(2*bound_num+area_den-1)/area_den;
struct Range {int lo=0,hi=D;};
struct Box {std::array<Range,7> s,d;};
struct Term {int slot;I coef;};
using Terms=std::array<Term,3>;
struct Run {
    int axis,low,high;
    std::uint64_t visits=0,undecided=0,charts=0,local=0;
    int deepest=0;
    std::string path;
    bool bump=false;
    bool lo(Range& a,I b) {
        if(b>a.hi)return false;
        if(b>a.lo){a.lo=int(b);bump=true;}
        return true;
    }
    bool hi(Range& a,I b) {
        if(b<a.lo)return false;
        if(b<a.hi){a.hi=int(b);bump=true;}
        return true;
    }
    bool propagate_order(Box& b) {
        for(int i=0;i<7;i++){
            if(!hi(b.d[i],b.s[i].hi)||!lo(b.s[i],b.d[i].lo))return false;
            if(i==low||i==high)
                if(!lo(b.d[i],b.s[i].lo)||!hi(b.s[i],b.d[i].hi))return false;
        }
        for(int i=0;i<6;i++){
            int gap=b.s[i+1].hi-b.s[i].lo;
            if(gap<=0)return false;
            for(int j=i;j<=i+1;j++)if(j!=axis){
                if(!lo(b.d[j],bound_num/(area_den*gap))||!b.d[j].hi)return false;
                I step=bound_num/(area_den*b.d[j].hi);
                if(!lo(b.s[i+1],b.s[i].lo+step)||!hi(b.s[i],b.s[i+1].hi-step))return false;
            }
        }
        return true;
    }
    struct Bound {I value;Terms s;};
    Bound upper(const Box& b,const std::array<int,3>& ids,const std::array<int,3>& signs,int dir) const{
        std::array<int,3> q;
        for(int h=0;h<3;h++){
            int z=dir*signs[h];
            const auto& r=b.d[ids[h]];
            q[h]=z*(z>0?r.hi:r.lo);
        }
        // F=q0*(sk-sj)+q1*(sk-si)+q2*(sj-si).
        Terms lin={Term{ids[0],-q[1]-q[2]},Term{ids[1],-q[0]+q[2]},Term{ids[2],q[0]+q[1]}};
        I value=0;
        for(auto term:lin){
            const auto& r=b.s[term.slot];
            value+=term.coef*(term.coef>=0?r.hi:r.lo);
        }
        return {value,lin};
    }
    bool constrain(Box& b,const std::array<int,3>& ids,const std::array<int,3>& signs,
                   int dir,const Bound& u) {
        if(u.value<both_ceil)return false;
        I slack=u.value-both_floor;
        for(auto t:u.s){
            if(t.coef==0)continue;
            auto& r=b.s[t.slot];I c=std::abs(t.coef),steps=(slack+c-1)/c;
            // Re-evaluation after any coordinate changes uses the original
            // preferred endpoint below. Only its opposite endpoint moves.
            if(t.coef>0){if(!lo(r,r.hi-steps))return false;}
            else if(!hi(r,r.lo+steps))return false;
        }
        const std::array<int,3> left={ids[1],ids[0],ids[0]},right={ids[2],ids[2],ids[1]};
        for(int h=0;h<3;h++){
            int c=b.s[right[h]].lo-b.s[left[h]].hi;
            if(c<=0)continue;
            I steps=(slack+c-1)/c;auto& r=b.d[ids[h]];
            if(dir*signs[h]>0){if(!lo(r,r.hi-steps))return false;}
            else if(!hi(r,r.lo+steps))return false;
        }
        return true;
    }
    bool triples(Box& b){
        for(int i=0;i<5;i++)for(int j=i+1;j<6;j++)for(int k=j+1;k<7;k++){
            std::array<int,3> ids={i,j,k};
            // The all-positive sum dominates every signed absolute sum.
            // If one slot is axial only the difference of the other two matters.
            for(int neg=0;neg<3;neg++){
                if((i==axis || j==axis || k==axis) && neg!=(i==axis?1:0))continue;
                std::array<int,3> signs={1,1,1};signs[neg]=-1;
                auto up=upper(b,ids,signs,1),dn=upper(b,ids,signs,-1);
                if(up.value<both_ceil){
                    if(!constrain(b,ids,signs,-1,dn))return false;
                }else if(dn.value<both_ceil && !constrain(b,ids,signs,1,up))return false;
            }
        }
        return true;
    }
    bool local_box(const Box& b) const {
#ifdef SHARP_MIRROR
        if(axis!=4||low!=0||high!=3)return false;
        constexpr I s[]={16381821,38804328,68186379,79876975,89229063,92381738,100000000};
        constexpr I d[]={16381821,29077000,22469591,79876975,0,82654410,36268359};
        constexpr I scale=100000000,radius=1800;
        for(int i=0;i<7;i++)
            if(I(b.s[i].lo)*scale<(s[i]-radius)*D || I(b.s[i].hi)*scale>(s[i]+radius)*D
               || I(b.d[i].lo)*scale<(d[i]-radius)*D || I(b.d[i].hi)*scale>(d[i]+radius)*D)return false;
        return true;
#else
        (void)b;return false;
#endif
    }
    void visit(Box b,int depth){
        visits++;deepest=std::max(deepest,depth);
        for(int pass=0;pass<6;pass++){
            bump=false;
            if(!propagate_order(b)||!triples(b))return;
            if(!bump)break;
        }
        if(local_box(b)){local++;return;}
        int slot=-1,width=1;
        for(int i=0;i<14;i++){
            int j=i%7;
            if(i>=7 && (j==axis||j==low||j==high))continue;
            Range r=i<7?b.s[j]:b.d[j];
            if(r.hi-r.lo>width){width=r.hi-r.lo;slot=i;}
        }
        if(slot<0||depth>=200){
            if(undecided==0){
                std::ofstream first(path+".box");
                first<<axis<<" "<<low<<" "<<high<<" "<<D<<"\n";
                for(int i=0;i<7;i++)first<<b.s[i].lo<<" "<<b.s[i].hi<<" "<<b.d[i].lo<<" "<<b.d[i].hi<<"\n";
            }
            undecided++;write(false);std::exit(3);
        }
        int j=slot%7;auto& r=slot<7?b.s[j]:b.d[j];
        int a=r.lo,c=r.hi,mid=(a+c)/2;
        r.hi=mid;visit(b,depth+1);
        r.lo=mid;r.hi=c;visit(b,depth+1);
    }
    void write(bool done){
        std::ofstream out(path);
        out<<"{\"axis_index\":"<<axis<<",\"charts\":"<<charts<<",\"nodes\":"<<visits
           <<",\"max_binary_depth\":"<<deepest<<",\"local\":"<<local<<",\"unresolved\":"<<undecided
           <<",\"complete\":"<<(done?"true":"false")<<"}\n";
    }
    void run(){
        for(low=0;low<7;low++)for(high=low;high<7;high++){
            if(high==axis || (low==axis && axis!=0) || low==6)continue;
            Box b;b.s[6].lo=D;b.d[axis].hi=0;
            b.s[low].hi=D/2;b.s[high].lo=std::max(b.s[high].lo,D/2);
            charts++;visit(b,0);write(false);
        }
        write(true);
    }
};
int main(int argc,char** argv){
    if(argc!=3)return 2;
    Run r;r.axis=std::stoi(argv[1]);r.path=argv[2];
    if(r.axis<0||r.axis>6)return 2;
    r.run();
}
