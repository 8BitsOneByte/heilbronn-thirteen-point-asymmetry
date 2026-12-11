// Keep exact rational feasible controls inside each implementation's clipped boxes.
#define main primary_cli
#include "oblique_cover.cpp"
#undef main
#define main projection_cli
#include "projection_replay.cpp"
#undef main
int main(){
    int mode,f;long long cases=0,tests=0;
    while(std::cin>>mode>>f){
        std::array<int,6> markers;for(int& k:markers)std::cin>>k;
        I t;std::cin>>t;
        std::array<Seg,16> values;for(auto& q:values)std::cin>>q.a>>q.b;
        for(int radius:{0,7,3700,130000}){
            auto expects=values,box=values;
            int g=mode==1?grid:G, k=mode==1?P:K;
            for(int n=0;n<16;n++){
                int lo=n==0?1:n==1&&mode==1?-g:0;
                int hi=n==0?k/3:n==1?(mode==1?2*g:3*g):(mode==1?g:2*g);
                box[n]={std::max(lo,box[n].a-radius),std::min(hi,box[n].b+radius)};
            }
            box[2+7+f]={0,0};
            if(mode==1){
                Oblique a;State s;a.fixed=f;a.area=t;a.contact=markers;
                for(int j=0;j<6;j++)a.mask[markers[j]]|=1<<(j/2);
                s.p=box[0];s.b=box[1];for(int j=0;j<14;j++)s.r[j]=box[2+j];
                for(int j=0;j<8;j++)if(!a.geometry(s)||!a.pairs(s.r)||!a.scan(s.r))return 3;
                box[0]=s.p;box[1]=s.b;for(int j=0;j<14;j++)box[j+2]=s.r[j];
            }else{
                Checker a;a.axis=f;a.roles=6;a.rank=markers;a.make_patterns();
                for(int j=0;j<6;j++)a.side[markers[j]]|=1<<(j/2);
                Cell c;auto convert=[](Seg s){return Interval{s.a,s.b};};
                c.tilt=convert(box[0]);c.offset=convert(box[1]);
                for(int i=0;i<7;i++){c.x[i]=convert(box[i+2]);c.v[i]=convert(box[i+9]);}
                for(int j=0;j<8;j++)if(!a.support(c)||!a.gaps(c,t)||!a.triangles(c,t))return 4;
                for(int i=0;i<7;i++){box[i+2]={c.x[i].l,c.x[i].u};box[i+9]={c.v[i].l,c.v[i].u};}
                box[1]={c.offset.l,c.offset.u};
            }
            for(int n=0;n<16;n++)if(box[n].a>expects[n].a||box[n].b<expects[n].b)return 5;
            tests++;
        }
        cases++;
    }
    std::cout<<cases<<" chart encodings; "<<tests<<" enclosing boxes retained";
    return cases==192?0:6;
}

