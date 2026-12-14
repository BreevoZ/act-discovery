// Z40. Union of spherical 5 arcmin caps on an arbitrary small circle.
// The input is an unwrapped patch, with a bit per translated exclusion.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <new>
#include <utility>
#include <vector>

namespace {
constexpr int dim=7, side=12;
constexpr double pi=3.14159265358979323846,turn=2.*pi;
inline double sq(double t){return t*t;}
inline double hav(double t){return sq(std::sin(.5*t));}

struct Pixel {
    int x,y,flag;
    double cosine;
};
using Bin=std::vector<Pixel>;
using Arc=std::pair<double,double>;

struct Cover {
    // Disjoint ordered closed arcs from -pi to pi.
    std::vector<Arc> arcs;
    void add(double lo,double hi){
        auto p=arcs.begin();
        while(p!=arcs.end() && p->second<lo) ++p;
        if(p==arcs.end() || p->first>hi){
            arcs.insert(p,Arc(lo,hi)); return;
        }
        p->first=std::min(p->first,lo);
        p->second=std::max(p->second,hi);
        auto q=p+1;
        while(q!=arcs.end() && q->first<=p->second){
            p->second=std::max(p->second,q->second);
            ++q;
        }
        if(q!=p+1) arcs.erase(p+1,q);
    }
    void cap(double center,double half){
        double lo=center-half,hi=center+half;
        if(lo < -pi){
            add(-pi,hi); add(lo+turn,pi);
        } else if(hi > pi){
            add(-pi,hi-turn); add(lo,pi);
        } else add(lo,hi);
    }
};

int calc(int n,int ny,int nx,double step,double d0,double h,const uint8_t* image,
         const double* queries,double* out){
    if(!(ny>0 && nx>0 && ny<=2400 && nx<=2400 && n>0 && n<=2000000
        && step>0. && step<.001 && h>=3.*step && h<.01
        && std::abs(d0)<1. && std::abs(d0+ny*step)<1.)) return 1;
    const int sx=(nx+side-1)/side,sy=(ny+side-1)/side;
    std::vector<Bin> bins(sx*sy);
    for(int j=0;j<ny;j++){
        double cc=std::cos(d0+step*j);
        for(int i=0;i<nx;i++){
            int k=j*nx+i,f=image[k];
            if(!f) continue;
            if(f>=(1<<dim)) return 2;
            // A center with all four adjacent centers also masked cannot
            // make an exposed boundary at h. Keep only possible edge pixels.
            if(i && i+1<nx && j && j+1<ny)
                f &= ~(image[k-1]&image[k+1]&image[k-nx]&image[k+nx]);
            if(f) bins[j/side*sx+i/side].push_back({i,j,f,cc});
        }
    }
    const double limit=hav(h);
    std::array<Cover,dim> ranges;
    for(int t=0;t<n;t++){
        double x=queries[4*t],y=queries[4*t+1],r=queries[4*t+2],phi=queries[4*t+3];
        if(!(x>=0. && x<nx && y>=0. && y<ny && r>=step && r<.04 && std::abs(phi)<=pi))
            return 3;
        double dec=d0+y*step,sd=std::sin(dec),cd=std::cos(dec);
        double sr=std::sin(.5*r),cr=std::cos(.5*r),sinr=std::sin(r),cosr=std::cos(r);
        double outer=r+h;
        double cx=std::cos(std::abs(dec)+outer);
        double height=outer/step,width=height/cx;
        if(y-height<0. || y+height>=ny || x-width<0. || x+width>=nx) return 4;
        int x0=int(x-width)/side,x1=int(x+width)/side;
        int y0=int(y-height)/side,y1=int(y+height)/side;
        const double high=hav(outer),low=hav(std::max(0.,r-h));
        const double full=hav(std::max(0.,h-r));
        for(auto& m:ranges) m.arcs.clear();
        for(int by=y0;by<=y1;by++){
            double dy=std::abs(by*side+.5*(side-1)-y);
            double bot=sq(.5*step*std::max(0.,dy-.5*(side-1)));
            double top=sq(.5*step*(dy+.5*(side-1)));
            for(int bx=x0;bx<=x1;bx++){
                const auto& block=bins[by*sx+bx];
                if(block.empty()) continue;
                double dx=std::abs(bx*side+.5*(side-1)-x);
                // Conservative for every possible center with sep <= outer.
                // sin(t/2)^2 >= .99*(t/2)^2 for |t| <= .1.
                double min2=bot+cx*cd*sq(.5*step*std::max(0.,dx-.5*(side-1)));
                double max2=top+sq(.5*step*(dx+.5*(side-1)));
                if(.99*min2>high || max2<low) continue;
                for(auto& p:block){
                    double dx=(p.x-x)*step,dy=(p.y-y)*step;
                    double ax=hav(dx);
                    double dist=hav(dy)+cd*p.cosine*ax;
                    if(dist>high || dist<low) continue;
                    if((h>=r && dist<=full) || (dist==0. && r<=h)){
                        for(int k=0;k<dim;k++) if(p.flag&(1<<k)) ranges[k].add(-pi,pi);
                        continue;
                    }
                    if(dist==0.) continue;
                    double sp=std::sqrt(dist),cp=std::sqrt(1.-dist);
                    double kappa=(limit-sq(sr*cp-cr*sp))/(2.*sp*cp*sinr);
                    double half=2.*std::asin(std::sqrt(std::clamp(kappa,0.,1.)));
                    double angle=std::atan2(std::sin(dy)+2.*sd*p.cosine*ax,p.cosine*std::sin(dx));
                    for(int k=0;k<dim;k++) if(p.flag&(1<<k)) ranges[k].cap(angle,half);
                }
            }
        }
        // Every uncovered gap has constant tag: any exposed boundary
        // belongs to an edge cap. At a midpoint, a failed interior center
        // inside h implies the closest rounded pixel also failed. Otherwise
        // step along the row towards x, then vertically towards y. Both
        // segments stay in the cap and a failed edge would occur on that path.
        int at_zero=-1;
        auto midpoint=[&](double theta){
            if(theta==0. && at_zero>=0) return at_zero;
            double north=sinr*std::sin(theta),west=sinr*std::cos(theta);
            double xx=x+std::atan2(west,cd*cosr-sd*north)/step;
            double yy=(std::asin(sd*cosr+cd*north)-d0)/step;
            int i=int(std::floor(xx+.5)),j=int(std::floor(yy+.5));
            if(i<0 || i>=nx || j<0 || j>=ny) return -1;
            int val=int(image[j*nx+i]);
            if(theta==0.) at_zero=val;
            return val;
        };
        for(int k=0;k<dim;k++){
            const auto& a=ranges[k].arcs;
            double right=-pi;
            double visible=0.;
            bool hit=true;
            for(std::size_t i=0;i<=a.size();i++){
                double start=i<a.size()?a[i].first:pi;
                if(start>right){
                    int f=midpoint(.5*(start+right));
                    if(f<0) return 5;
                    if(!(f&(1<<k))){
                        visible+=start-right;
                        if((phi>right || (i==0 && phi==right)) &&
                           (phi<start || (i==a.size() && phi==start))) hit=false;
                    }
                }
                if(i<a.size()) right=a[i].second;
            }
            out[2*dim*t+k]=std::clamp(1.-visible/turn,0.,1.);
            out[2*dim*t+dim+k]=hit;
        }
    }
    return 0;
}
}

extern "C" int bearing_caps(int n,int ny,int nx,double step,double d0,double h,
    const uint8_t* image,const double* queries,double* out){
    try{return calc(n,ny,nx,step,d0,h,image,queries,out);}
    catch(const std::bad_alloc&){return 6;}
}
