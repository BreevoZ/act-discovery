// Z27e. Exact two-mask spherical clearances with a conservative 8x8 occupancy shortcut.
#include <cmath>
#include <algorithm>
#include <cstdint>

namespace {
bool clear(const uint16_t *mask,int nx,double x,double y,double lat,double step,double r){
    double a=std::sin(.5*r); a*=a;
    double c=std::cos(lat);
    int j0=int(std::ceil(y-r/step)),j1=int(std::floor(y+r/step));
    for(int j=j0;j<=j1;j++){
        const uint16_t *p=mask+int64_t(j)*(nx+1);
        double d=(j-y)*step,m=std::sin(.5*d);
        double t=(a-m*m)/(c*std::cos(lat+d));
        if(t<0.) continue;
        double w=2.*std::asin(std::sqrt(t))/step;
        int lo=int(std::ceil(x-w)),hi=int(std::floor(x+w))+1;
        if(lo>=hi) continue;
        if(lo<0){lo+=nx;hi+=nx;}
        if(lo>=nx){lo-=nx;hi-=nx;}
        if(hi>nx ? (p[nx]!=p[lo] || p[hi-nx]) : p[hi]!=p[lo]) return false;
    }
    return true;
}

bool empty(const int32_t *coarse,int nx,int ny,double x,double y,int pad){
    if(x<pad || x+pad>=nx || y<pad || y+pad>=ny) return false;
    int l=int(x-pad)/8,r=int(x+pad)/8+1;
    int t=int(y-pad)/8,b=int(y+pad)/8+1;
    int width=nx/8+1;
    return coarse[b*width+r]-coarse[b*width+l]==coarse[t*width+r]-coarse[t*width+l];
}
}

// Geometry rows are x, y in continuous pixel units and latitude in radians.
// Bounds |lat|<=0.5, wide<=0.01 imply max longitude half-width <1.25*wide.
extern "C" int bearing_masks(int n,int ny,int nx,const uint16_t *foot,const uint16_t *src,
     const int32_t *coarse,const double *geo,double small,double wide,double step,uint8_t *flag){
    if(n<1 || nx%8 || nx<64 || nx>65534 || ny<32 || ny>100000 ||
       !(step>0. && small>=step && small<=wide && wide<=.01 && wide/step<nx*.05)) return 1;
    int pad=int(std::ceil(1.25*wide/step))+2;
    for(int i=0;i<n;i++){
        auto p=geo+3LL*i;
        double x=p[0],y=p[1],lat=p[2];
        if(!(x>=0 && x<=nx && std::isfinite(y) && std::abs(lat)<=.5)) return 2;
        flag[i]=0;
        if(y<wide/step || y+wide/step>ny-1) continue;
        if(empty(coarse,nx,ny,x,y,pad)) {flag[i]=2;continue;}
        if(!clear(foot,nx,x,y,lat,step,wide)) continue;
        if(clear(src,nx,x,y,lat,step,wide)) flag[i]=2;
        else if(clear(src,nx,x,y,lat,step,small)) flag[i]=1;
    }
    return 0;
}
