// Independent replay in physical projections: high precision integers only.
// x=s+p*u, signed transverse displacement z=u-3*p*s+b. See the supplement.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
using I=std::int64_t;
constexpr int G=360000, K=3600;
struct Interval {int l=0,u=2*G; int width()const{return u-l;}};
struct Cell {std::array<Interval,7>x,v;Interval tilt,offset;}; // offset=(b+1)*G
I up(I n,I d){return (n+d-1)/d;} // nonnegative dividend
struct Checker {
    int axis, roles; std::array<int,6>rank{};std::array<int,7>side{};
    I nodes=0,open=0,charts=0;int depth=0;bool change=false;
    struct Pattern {std::array<int,3> id,sign;};
    std::vector<Pattern>patterns;
    bool lower(Interval &r,I l){
        if(l>r.u)return false;if(l>r.l){r.l=int(l);change=true;}return true;
    }
    bool upper(Interval &r,I u){
        if(u<r.l)return false;if(u<r.u){r.u=int(u);change=true;}return true;
    }
    // Bound a variable in a single affine halfspace after eliminating the other two
    // at their most permissive endpoints. All divisions enclose real coordinates.
    bool plane(Interval& x,Interval& v,Interval& b,int a,int c,int e,I h){
        const std::array<Interval*,3> row={&x,&v,&b};
        const std::array<int,3> coeff={a,c,e}; I room=h;
        for(int k=0;k<3;k++)room-=I(coeff[k])*(coeff[k]<0?row[k]->u:row[k]->l);
        if(room<0)return false;
        for(int k=0;k<3;k++){
            int f=coeff[k]; if(f>0&&!upper(*row[k],row[k]->l+up(room,f)))return false;
            if(f<0&&!lower(*row[k],row[k]->u-up(room,-f)))return false;
        }
        return true;
    }
    bool support(Cell& c){
        int a=c.tilt.l,b=c.tilt.u;
        if(roles==6){
            const int ml=G/2-(G/K)*b/2, mu=G/2-(G/K)*a/2;
            const int pl=G/2+(G/K)*a/2, pu=G/2+(G/K)*b/2;
            if(!upper(c.x[rank[0]],mu)||!lower(c.x[rank[1]],ml)||
               !upper(c.x[rank[2]],pu)||!lower(c.x[rank[3]],pl)||
               !upper(c.x[rank[4]],G)||!lower(c.x[rank[5]],G))return false;
        }
        I capHi=I(K+b)*G+up(3*I(G)*b*b,K);
        I capLo=I(K+a)*G+3*I(G)*a*a/K;
        for(int j=0;j<7;j++){
            auto &x=c.x[j],&v=c.v[j],&B=c.offset;int m=side[j];
            if(!plane(x,v,B,K,a,a,capHi)||
               !plane(x,v,B,3*a-K,K+a,-(K+a),-I(K+a)*G)||
               !plane(x,v,B,-K-3*b,K-b,K-b,I(K-b)*G))return false;
            if((m&1)&&!plane(x,v,B,K+3*a,a-K,a-K,-I(K-a)*G))return false;
            if((m&2)&&!plane(x,v,B,K-3*b,-K-b,K+b,I(K+b)*G))return false;
            if((m&4)&&!plane(x,v,B,-K,-b,-b,-capLo))return false;
        }
        return true;
    }
    void make_patterns(){
        for(int i=0;i<5;i++)for(int j=i+1;j<6;j++)for(int k=j+1;k<7;k++){
            std::array<int,3> id={i,j,k};int first=i==axis?1:0;
            for(int mask=0;mask<8;mask++){
                if((mask>>first)&1)continue;
                std::array<int,3> s={1,-1,1};bool keep=true;
                for(int h=0;h<3;h++){
                    if((mask>>h)&1){s[h]=-s[h];if(id[h]==axis)keep=false;}
                    if(id[h]==axis)s[h]=0;
                }
                if(keep)patterns.push_back({id,s});
            }
        }
    }
    bool gaps(Cell& c,I t){
        for(int i=0;i<6;i++)for(int j=i;j<=i+1;j++)if(j!=axis){
            int gap=c.x[i+1].u-c.x[i].l,d=c.v[j].u;
            if(gap<=0||I(gap)*d<t)return false;
            if(!lower(c.x[i+1],c.x[i].l+t/d)||!upper(c.x[i],c.x[i+1].u-t/d)||
               !lower(c.v[j],t/gap))return false;
        }
        return true;
    }
    struct Linear {I top;std::array<int,3>coef;};
    Linear envelope(const Cell& c,const Pattern& h,int sense){
        int v[3];
        for(int j=0;j<3;j++){
            auto z=c.v[h.id[j]];int s=sense*h.sign[j];v[j]=s*(s>=0?z.u:z.l);
        }
        std::array<int,3>a={-v[1]-v[2],v[2]-v[0],v[0]+v[1]};I top=0;
        for(int j=0;j<3;j++){
            auto x=c.x[h.id[j]];top+=I(a[j])*(a[j]>0?x.u:x.l);
        }
        return {top,a};
    }
    bool triangles(Cell& c,I t){
        for(const Pattern& h:patterns){
            auto f=envelope(c,h,1),g=envelope(c,h,-1);
            if(f.top>=2*t&&g.top>=2*t)continue;
            int sign=f.top>=g.top?1:-1;auto u=sign==1?f:g;I slack=u.top-2*t;
            if(slack<0)return false;
            for(int k=0;k<3;k++){
                int a=u.coef[k];auto& x=c.x[h.id[k]];
                if(a>0&&!lower(x,x.u-up(slack,a)))return false;
                if(a<0&&!upper(x,x.l+up(slack,-a)))return false;
            }
            const int left[]={1,0,0},right[]={2,2,1};
            for(int k=0;k<3;k++){
                int d=c.x[h.id[right[k]]].l-c.x[h.id[left[k]]].u;
                if(d<=0)continue;
                int s=sign*h.sign[k];auto& v=c.v[h.id[k]];
                if(s>0&&!lower(v,v.u-up(slack,d)))return false;
                if(s<0&&!upper(v,v.l+up(slack,d)))return false;
            }
        }
        return true;
    }
    void search(Cell c,int level){
        ++nodes;depth=std::max(depth,level);
        I t=(I(G)*G/2000000)*53113*(I(K)*K+3*I(c.tilt.l)*c.tilt.l)/(I(K)*K);
        for(int n=0;n<6;n++){
            change=false;if(!support(c)||!gaps(c,t)||!triangles(c,t))return;
            if(!change)break;
        }
        Interval* slot=nullptr;int best=0;
        auto score=[&](Interval& r,int w){
            if(r.width()>1&&r.width()*w>best){best=r.width()*w;slot=&r;}
        };
        score(c.tilt,3*G/K);score(c.offset,1);
        for(int k=6;k>=0;k--){score(c.v[k],2);score(c.x[k],3);}
        if(!slot||level>200){++open;return;}
        Interval save=*slot;int parts=std::min(3,save.width());
        for(int j=0;j<parts;j++){
            *slot={save.l+j*save.width()/parts,save.l+(j+1)*save.width()/parts};
            search(c,level+1);
        }
    }
    void list(int pos,int first,int a,int b){
        if(pos<roles){for(int i=first;i<7;i++){rank[pos]=i;list(pos+1,i,a,b);}return;}
        side.fill(0);for(int j=0;j<roles;j++)side[rank[j]]|=1<<(j/(roles/3));
        Cell c;c.tilt={a,b};c.offset={0,3*G};c.v[axis]={0,0};
        charts++;search(c,0);
    }
};
int main(int argc,char**argv){
    if(argc!=5)return 2;
    int a=std::stoi(argv[1]),b=std::stoi(argv[2]);
    Checker c;c.axis=std::stoi(argv[3]);c.roles=std::stoi(argv[4]);
    if(a<=0||b>K/3||a>b||c.axis<0||c.axis>6||(c.roles!=3&&c.roles!=6))return 2;
    c.make_patterns();
    int strips=1;
#ifdef TILE_PARAM
    strips=std::max(1,(b-a+TILE_PARAM-1)/TILE_PARAM);
#endif
    for(int j=0;j<strips;j++)
        c.list(0,0,a+j*(b-a)/strips,a+(j+1)*(b-a)/strips);
    std::cout<<"{\"p_lo\":"<<a<<",\"p_hi\":"<<b<<",\"fixed\":"<<c.axis
             <<",\"roles\":"<<c.roles<<",\"strips\":"<<strips<<",\"charts\":"<<c.charts<<",\"nodes\":"<<c.nodes
             <<",\"open\":"<<c.open<<",\"max_depth\":"<<c.depth<<"}\n";
    return c.open?3:0;
}

