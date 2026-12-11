// An integer interval cover of the oblique reflection charts for H_13(T).
// See README.md and Section 11 of the accompanying manuscript for contact roles and grid conventions.
#include "triangle_bounds.hpp"
#include <iostream>
#include <cstdlib>
#include <limits>
constexpr int P=6000;
#ifdef THREE_CONTACTS
constexpr int role_count=3;
#else
constexpr int role_count=6;
#endif
struct State {Region r{}; Seg p,b;};
Z ceilquot(Z n,Z d){return (n+d-1)/d;} // n>=0,d>0
struct Oblique:Check{
    std::array<int,6> contact{};
    std::array<int,7> mask{};
    Z budget=0, roots=0;
    bool le(Seg& x,Seg& y,Seg& z,int A,int B,int C,Z limit){
        Seg* vars[]={&x,&y,&z}; int co[]={A,B,C};
        Z slack=limit;
        for(int j=0;j<3;j++)slack-=Z(co[j])*(co[j]>=0?vars[j]->a:vars[j]->b);
        if(slack<0)return false;
        for(int j=0;j<3;j++)if(co[j]){
            Seg &v=*vars[j]; int keep=int(std::min<Z>(v.width(),ceilquot(slack,std::abs(co[j]))));
            if(!(co[j]>0?clip(v,v.a,v.a+keep):clip(v,v.b-keep,v.b)))return false;
        }
        return true;
    }
    bool midpoint(State& s,int side){
        const int midpoint_u[]={-grid/2,grid/2,0};
        const int c=midpoint_u[side];
        const int h=side==2?grid:grid/2;
        Z v[]={Z(s.p.a)*(c+s.b.a),Z(s.p.a)*(c+s.b.b),Z(s.p.b)*(c+s.b.a),Z(s.p.b)*(c+s.b.b)};
        Z nlo=Z(P)*(Z(h)*P+*std::min_element(v,v+4));
        Z nhi=Z(P)*(Z(h)*P+*std::max_element(v,v+4));
        Z dlo=Z(P)*P+3*Z(s.p.a)*s.p.a, dhi=Z(P)*P+3*Z(s.p.b)*s.p.b;
        // The physical midpoint height lies in [0,1] for the admissible b.
        if(nhi<0)return false;
        int lo=int(std::max<Z>(0,nlo)/dhi),hi=int(ceilquot(nhi,dlo));
        return clip(s.r[contact[2*side]],0,hi)&&clip(s.r[contact[2*side+1]],lo,grid);
    }
    bool geometry(State& s){
        int pl=s.p.a,ph=s.p.b;
        // b <= 3p and b >= (3p-1)/2 from the signed offsets of the midpoints.
        if constexpr(role_count==6){
            if(!clip(s.b,(3*pl-P)*(grid/P)/2,3*ph*(grid/P)))return false;
            for(int k=0;k<3;k++)if(!midpoint(s,k))return false;
        }
        for(int k=0;k<7;k++){
            Seg &y=s.r[k], &d=s.r[k+7], &b=s.b;
            if(!le(y,d,b,P,pl,0,Z(P)*grid))return false;
            if(!le(y,d,b,-(P-3*pl),P+pl,-P,0))return false;
            if(!le(y,d,b,-(P+3*ph),P-ph,P,0))return false;
            if((mask[k]&1)&&!le(y,d,b,P+3*pl,-(P-pl),-P,0))return false;
            if((mask[k]&2)&&!le(y,d,b,P-3*ph,-(P+ph),P,0))return false;
            if((mask[k]&4)&&!le(y,d,b,-P,-ph,0,-Z(P)*grid))return false;
            if(!clip(y,d.a,grid)||!clip(d,0,y.b))return false;
        }
        return true;
    }
    void walk(State s,int depth){
        ++nodes;maxdepth=std::max(maxdepth,depth);
        area=(Z(grid)*grid/2000000)*53113*P*P/(Z(P)*P+3*Z(s.p.b)*s.p.b);
        for(int it=0;it<8;it++){
            changed=false;if(!geometry(s)||!pairs(s.r))return;
            if(it==0 && changed){if(!geometry(s)||!pairs(s.r))return;}
            if(!scan(s.r))return;
            if(!changed)break;
        }
        int index=-1,score=0;
        for(int j=0;j<16;j++){
            Seg &q=j<14?s.r[j]:j==14?s.b:s.p;
            int weight=j==15?grid/P*2:j==14?1:j<7?3:2;
            if(q.width()>1&&q.width()*weight>score){index=j;score=q.width()*weight;}
        }
        if(index<0||depth>240||(budget&&nodes>=budget)){++open;return;}
        Seg &q=index<14?s.r[index]:index==14?s.b:s.p;
        Seg save=q;int middle=(q.a+q.b)/2;
        q.b=middle;walk(s,depth+1);q=save;q.a=middle;walk(s,depth+1);
    }
    void enumerate(int i,int minimum,int lo,int hi){
        if(i<role_count){
            for(int k=minimum;k<7;k++){contact[i]=k;enumerate(i+1,k,lo,hi);}
            return;
        }
        mask.fill(0);
        for(int j=0;j<role_count;j++)mask[contact[j]]|=1<<(j/(role_count/3));
        State s;s.p={lo,hi};s.b={-grid,2*grid};s.r[7+fixed]={0,0};
        roots++;walk(s,0);
    }
};
int main(int argc,char**argv){
    if(argc<4)return 2;
    int lo=std::stoi(argv[1]),hi=std::stoi(argv[2]),f=std::stoi(argv[3]);
    if(lo<=0||hi>2000||lo>hi||f<0||f>6)return 2;
    Oblique c;c.fixed=f;c.budget=argc>4?std::stoll(argv[4]):0;
    c.enumerate(0,0,lo,hi);
    std::cout<<"{\"p_lo\":"<<lo<<",\"p_hi\":"<<hi<<",\"fixed\":"<<f
             <<",\"charts\":"<<c.roots<<",\"nodes\":"<<c.nodes<<",\"open\":"<<c.open
             <<",\"max_depth\":"<<c.maxdepth<<"}\n";
    return c.open?3:0;
}

