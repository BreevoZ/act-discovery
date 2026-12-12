// Evaluate exact two-center polynomial weights on native FITS CAR pixel centers.
// The Python wrapper checks array shapes, WCS and native representation.
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <algorithm>
#include "polynomials.hpp"

constexpr int orders=3;
constexpr int statistics=4;

static inline double pixel(const unsigned char *map, long pos) {
    uint32_t f;
    std::memcpy(&f,map+pos*4,4);
#if __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
    f=__builtin_bswap32(f);
#endif
    float value;
    std::memcpy(&value,&f,4);
    return value;
}

struct Moments {
    double plus=0,minus=0,tplus=0,tminus=0;
    double high=0,low=0,thigh=0,tlow=0;
    inline void add(double flux,double k,double y) {
        const double a=std::max(k,0.), b=std::max(-k,0.);
        plus+=a; minus+=b;
        high+=a*flux; low+=b*flux;
        const double c=std::max(k*y,0.), d=std::max(-k*y,0.);
        tplus+=c; tminus+=d;
        thigh+=c*flux; tlow+=d*flux;
    }
    inline void store(double *out) const {
        out[0]=high/plus-low/minus;
        out[1]=thigh/tplus-tlow/tminus;
        out[2]=high/plus;
        out[3]=low/minus;
    }
};

// geometry columns: center_column, center_row, declination, c, phi
// radians except the zero-based center pixel coordinates. c is half-separation.
extern "C" int measure(long n, const double *geometry, const unsigned char *map,
                       int ny,int nx,double dra,double ddec,double factor,
                       double *output,int workers) {
    if (n<0 || nx<2 || ny<2 || dra>=0 || ddec<=0 || factor<=0 || workers<1) return 1;
    int skipped=0;
    #pragma omp parallel for schedule(dynamic,32) num_threads(workers) reduction(+:skipped)
    for(long b=0;b<n;++b) {
        const double *row=geometry+5*b;
        const double cx=row[0],cy=row[1],dec=row[2],c=row[3],phi=row[4];
        const double H=c*factor,h=2*std::sin(H*.5),h2=h*h;
        const double k= h/(2*std::tan(c)),kap=k*k;
        const double sd=std::sin(dec),cd=std::cos(dec);
        const double cp=std::cos(phi),sp=std::sin(phi);
        const double half=std::asin(std::sin(H)/cd)/std::abs(dra);
        int i0=int(std::ceil(cx-half)),i1=int(std::floor(cx+half));
        int j0=int(std::ceil(cy-H/ddec)),j1=int(std::floor(cy+H/ddec));
        if(j0<0 || j1>=ny || i1-i0+1>2048 || i0 < -nx || i1>=nx*2) {
            skipped+=1;
            continue;
        }
        double sina[2048],omc[2048];
        int index[2048];
        for(int i=i0;i<=i1;++i) {
            const double da=dra*(i-cx);
            const double t=std::sin(.5*da);
            sina[i-i0]=std::sin(da);
            omc[i-i0]=2*t*t;
            index[i-i0]=(i+nx)%nx;
        }
        Moments accum[orders];
        for(int j=j0;j<=j1;++j) {
            const double lat=ddec*(j-cy),st=std::sin(.5*lat);
            const double u=4*st*st/h2,ct=std::cos(dec+lat),v=2*ct*cd/h2;
            const double sy=std::sin(lat);
            for(int i=0;i<=i1-i0;++i) {
                double s=u+v*omc[i];
                if(s>=1.) continue;
                double w=-ct*sina[i],n0=sy+ct*sd*omc[i];
                double x=(cp*w+sp*n0)/h,y=(cp*n0-sp*w)/h;
                double values[orders];
                polynomials(s,x*x,h2,kap,values);
                double f=pixel(map,long(j)*nx+index[i]);
                // Pixel solid angle is proportional to cos(pixel declination).
                for(int l=0;l<orders;++l) accum[l].add(f,values[l]*ct,y);
            }
        }
        for(int l=0;l<orders;++l) accum[l].store(output+(b*orders+l)*statistics);
    }
    return skipped;
}
