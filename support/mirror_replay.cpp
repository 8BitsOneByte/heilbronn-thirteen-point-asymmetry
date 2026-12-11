// Independent sharp mirror cover. Decimal endpoint grid, ternary splits,
// clipping from endpoint envelopes. Does not import the ordered-height solver.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <string>
using Z=std::int64_t;
constexpr int grid=10000000;
constexpr Z area=(Z(grid)*grid/4000000)*104233;
struct Seg {int a=0,b=grid;int width()const{return b-a;}};
using Region=std::array<Seg,14>;
using Three=std::array<int,3>;
struct Check {
    int fixed,low,high;
    std::string path;
    Z nodes=0,boxed=0,open=0,cases=0;int maxdepth=0;
    bool changed=false;
    bool clip(Seg &s,int a,int b){
        int x=std::max(s.a,a),y=std::min(s.b,b);
        changed|=(x!=s.a || y!=s.b);
        s={x,y};return x<=y;
    }
    bool first(Region& r){
        for(int j=0;j<7;j++){
            if(j==low || j==high){
                Seg h={std::max(r[j].a,r[7+j].a),std::min(r[j].b,r[7+j].b)};
                if(!clip(r[j],h.a,h.b)||!clip(r[j+7],h.a,h.b))return false;
            }else if(!clip(r[j],r[j+7].a,grid)||!clip(r[j+7],0,r[j].b))return false;
        }
        for(int a=6;a>=0;a--)for(int b=a+1;b<7;b++){
            int gap=r[b].b-r[a].a;
            if(gap<=0)return false;
            int required=0;
            for(int k:{a,b})if(k!=fixed){
                Seg& d=r[7+k];
                if(Z(gap)*d.b<area)return false;
                if(!clip(d,int(area/gap),grid))return false;
                required=std::max(required,int(area/d.b));
            }
            if(!clip(r[a],0,r[b].b-required)||!clip(r[b],r[a].a+required,grid))return false;
        }
        return true;
    }
    struct Envelope{Z top;Three slope;};
    static Envelope extremum(const Three& index,const Region& r,Three offsets){
        Three slope={-offsets[1]-offsets[2],offsets[2]-offsets[0],offsets[0]+offsets[1]};
        Z top=0;
        for(int j=0;j<3;j++){
            const Seg& h=r[index[j]];
            top+=Z(slope[j])*(slope[j]>=0?h.b:h.a);
        }
        return {top,slope};
    }
    // A convex envelope between two endpoint upper bounds U and V lies
    // below their chord. Clip the end that cannot attain the threshold.
    bool shave(Seg& s,Seg original,bool bad_left,Z bad,Z good){
        if(bad>=2*area)return true;
        if(good<2*area||original.width()==0)return false;
        Z slope=(good-bad+original.width()-1)/original.width();
        int trim=int((2*area-bad)/slope);
        return bad_left?clip(s,original.a+trim,grid):clip(s,0,original.b-trim);
    }
    bool face(Region& r,Three ids,Three sign){
        Three high_d{},low_d{};
        for(int j=0;j<3;j++){
            Seg d=r[7+ids[j]];
            high_d[j]=sign[j]*(sign[j]>0?d.b:d.a);
            low_d[j]=-sign[j]*(sign[j]<0?d.b:d.a);
        }
        auto pos=extremum(ids,r,high_d),neg=extremum(ids,r,low_d);
        if(pos.top>=2*area&&neg.top>=2*area)return true;
        if(pos.top<2*area&&neg.top<2*area)return false;
        if(pos.top<2*area){pos=neg;high_d=low_d;for(int& v:sign)v=-v;}
        Region old=r;
        for(int j=0;j<3;j++){
            int k=ids[j],s=pos.slope[j];
            Z bad=pos.top-Z(std::abs(s))*old[k].width();
            if(!shave(r[k],old[k],s>0,bad,pos.top))return false;
            if(k==fixed || old[7+k].width()==0)continue;
            Three alt=high_d;
            alt[j]=sign[j]*(sign[j]>0?old[7+k].a:old[7+k].b);
            Z other=extremum(ids,old,alt).top;
            if(!shave(r[7+k],old[7+k],sign[j]>0,other,pos.top))return false;
        }
        return true;
    }
    bool scan(Region& r){
        for(int k=6;k>=2;k--)for(int j=k-1;j>=1;j--)for(int i=0;i<j;i++){
            Three ids={i,j,k};
            if(i==fixed||j==fixed||k==fixed){
                Three signs={1,1,1};signs[k==fixed?1:2]=-1;
                if(!face(r,ids,signs))return false;
            }else for(int z=2;z>=0;z--){
                Three signs={1,1,1};signs[z]=-1;
                if(!face(r,ids,signs))return false;
            }
        }
        return true;
    }
    bool local(const Region& r) const{
        if(fixed!=4||low!=0||high!=3)return false;
        const int pp[14]={16381821,38804328,68186379,79876975,89229063,92381738,100000000,
                          16381821,29077000,22469591,79876975,0,82654410,36268359};
        for(int i=0;i<14;i++)if(10*r[i].a<pp[i]-1800||10*r[i].b>pp[i]+1800)return false;
        return true;
    }
    void walk(Region r,int dep){
        nodes++;maxdepth=std::max(maxdepth,dep);
        for(int j=0;j<7;j++){
            changed=false;if(!first(r)||!scan(r))return;
            if(!changed)break;
        }
        if(local(r)){boxed++;return;}
        int chosen=-1,score=0;
        for(int i=13;i>=0;i--){
            if(i>=7 && (i-7==fixed||i-7==low||i-7==high))continue;
            int w=r[i].width(),s=w*(i<7?5:4);
            if(w>1 && s>score){score=s;chosen=i;}
        }
        if(chosen<0||dep>160){open++;return;}
        auto range=r[chosen];int w=range.width();
        int n=std::min(3,w);
        for(int j=0;j<n;j++){
            r[chosen]={range.a+w*j/n,range.a+w*(j+1)/n};
            walk(r,dep+1);
        }
    }
    void publish(bool complete) const{
        std::ofstream out(path);
        out<<"{\"axis\":"<<fixed<<",\"charts\":"<<cases<<",\"regions\":"<<nodes
           <<",\"local\":"<<boxed<<",\"unresolved\":"<<open<<",\"depth\":"<<maxdepth
           <<",\"complete\":"<<(complete?"true":"false")<<"}\n";
    }
    void run(){
        for(high=6;high>=0;high--)for(low=0;low<=high;low++){
            if(high==fixed||low==6||(low==fixed&&fixed!=0))continue;
            Region r{};r[6]={grid,grid};r[7+fixed]={0,0};
            r[high].a=std::max(r[high].a,grid/2);r[low].b=grid/2;
            cases++;walk(r,0);publish(false);
        }
        publish(true);
    }
};
int main(int argc,char** argv){
    if(argc!=3)return 2;
    Check v;v.fixed=std::stoi(argv[1]);v.path=argv[2];
    if(v.fixed<0||v.fixed>6)return 2;
    v.run();return v.open?3:0;
}
