#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <string>
using Z=std::int64_t;
constexpr int grid=600000;

struct Seg {int a=0,b=grid;int width()const{return b-a;}};
using Region=std::array<Seg,14>;
using Three=std::array<int,3>;
struct Check {
    int fixed; Z area=0;
    std::string path;
    Z nodes=0,boxed=0,open=0,cases=0;int maxdepth=0;
    bool changed=false;
    bool clip(Seg &s,int a,int b){
        int x=std::max(s.a,a),y=std::min(s.b,b);
        changed|=(x!=s.a || y!=s.b);
        s={x,y};return x<=y;
    }
    bool pairs(Region& r){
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
};
