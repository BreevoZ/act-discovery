// Exact periodic CAR disk tests for large displaced samples. Coordinates in radians
// for latitudes and angular scales, native pixel units for row and column indices.
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace {
bool empty(const int32_t *tile,int nx,int ny,double x,double y,int pad) {
    if(x<pad || y<pad || x+pad>=nx || y+pad>=ny) return false;
    int l=int(x-pad)/8,r=int(x+pad)/8+1;
    int a=int(y-pad)/8,b=int(y+pad)/8+1;
    int stride=nx/8+1;
    return tile[b*stride+r]-tile[b*stride+l]==tile[a*stride+r]-tile[a*stride+l];
}

bool disk(const uint16_t *mask,int nx,double x,double y,double lat,
          double step,double r,double limit) {
    const double c=std::cos(lat);
    int j0=int(std::ceil(y-r/step)),j1=int(std::floor(y+r/step));
    bool any=false;
    for(int j=j0;j<=j1;j++) {
        const uint16_t *p=mask+int64_t(j)*(nx+1);
        double d=(j-y)*step,m=std::sin(.5*d);
        double t=(limit-m*m)/(c*std::cos(lat+d));
        if(t<0. || std::abs(d)>r) continue;
        double w=2.*std::asin(std::sqrt(t))/step;
        int lo=int(std::ceil(x-w)),hi=int(std::floor(x+w))+1;
        if(lo>=hi) continue;
        any=true;
        if(lo<0) {lo+=nx;hi+=nx;}
        if(lo>=nx) {lo-=nx;hi-=nx;}
        if(hi>nx ? (p[nx]!=p[lo] || p[hi-nx]) : p[hi]!=p[lo]) return false;
    }
    return any;
}
}

extern "C" int radio_clearance(int n,int ny,int nx,const uint16_t *mask,
    const int32_t *tile,const double *xyz,double step,double radius,int threads,uint8_t *out) {
    if(n<1 || nx%8 || nx<64 || nx>65534 || ny<16 || ny>100000 ||
       !(step>0. && radius>=step && radius<=.02 && radius/step<nx*.05) ||
       threads<1 || threads>8) return 1;
    // Maximum longitude span from the centre is asin(sin(r)/cos(lat)).
    // With |lat|<=0.7 and r<=0.02 this is smaller than 1.5 r.
    const int pad=int(std::ceil(1.5*radius/step))+2;
    const double u=std::sin(.5*radius),limit=u*u;
    int invalid=0;
    #pragma omp parallel for schedule(static) num_threads(threads) reduction(|:invalid)
    for(int i=0;i<n;i++) {
        const double *p=xyz+3LL*i;
        const double x=p[0],y=p[1],lat=p[2];
        out[i]=0;
        if(!(x>=0 && x<=nx && std::isfinite(y) && std::abs(lat)<=.7)) {invalid=1;continue;}
        if(y-radius/step<0. || y+radius/step>ny-1) continue;
        out[i]=empty(tile,nx,ny,x,y,pad) || disk(mask,nx,x,y,lat,step,radius,limit);
    }
    return invalid ? 2 : 0;
}
