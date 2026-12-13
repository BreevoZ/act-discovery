// Z28. Exact pixel-center membership on a CAR patch, with optional subpixels.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>
#include <new>

namespace {
constexpr int maps=5, axes=16, cols=2+2*maps;
constexpr int width=1+cols;
// Sum of a row prefix at the edge of subpixel e in piecewise constant data.
inline void span(double *dst, const double *row, int a, int b, int sub, double weight) {
    if(sub==1) {
        const double *left=row+cols*a, *right=row+cols*b;
        for(int k=0;k<cols;k++) dst[k+1]+=weight*(right[k]-left[k]);
    } else {
        int i=a/sub, j=b/sub;
        double da=a-i*sub, db=b-j*sub;
        const double *left=row+cols*i, *right=row+cols*j;
        for(int k=0;k<cols;k++) {
            double x=sub*(right[k]-left[k]);
            if(db>0.) x+=db*(right[k+cols]-right[k]);
            if(da>0.) x-=da*(left[k+cols]-left[k]);
            dst[k+1]+=weight*x;
        }
    }
    dst[0]+=weight*(b-a);
}
}

// Input edge squared sine of half-angle. Positive dy and absolute dx are equal.
// Apertures use strict less-than. The enclosing rectangle must fit on the patch.
extern "C" int radius_cells(int n,int ny,int nx,int sub,double delta,double dec0,
           const double *pos,const double *sin2,const uint8_t *flag,
           const double *im,double *out) {
    if(n<=0||ny<=0||nx<=0||nx>2048||ny>2048||sub<1||sub>16||n>200000||
       !(delta>0. && delta<.01 && std::abs(dec0)<1.3 && std::abs(dec0+ny*delta)<1.3))
        return 1;
    std::vector<double> buffer;
    size_t stride=(nx+1)*cols;
    try {buffer.resize(ny*stride);} catch(const std::bad_alloc&){return 2;}
    for(int y=0;y<ny;y++){
        double *row=buffer.data()+y*stride;
        for(int x=0;x<nx;x++){
            int j=y*nx+x;
            int label=flag[j];
            if(label>2) return 3;
            double *l=row+cols*x, *r=l+cols;
            r[0]=l[0]+(label>0); r[1]=l[1]+(label==2);
            for(int k=0;k<maps;k++){
                double v=label ? im[maps*j+k] : 0.;
                if(!std::isfinite(v)) return 4;
                r[2+k]=l[2+k]+v;
                r[2+maps+k]=l[2+maps+k]+(label==2?v:0.);
            }
        }
    }
    double step=delta/sub;
    for(int i=0;i<n;i++){
        double x=pos[2*i], y=pos[2*i+1];
        if(!(x>=0. && x<nx && y>=0. && y<ny)) return 5;
        double cx=(x+.5)*sub-.5, cy=(y+.5)*sub-.5;
        double dc=dec0+y*delta, cc=std::cos(dc);
        const double *v=sin2+axes*i;
        double *m=out+width*axes*i;
        std::fill(m,m+width*axes,0.);
        for(int k=0;k<axes;k++) if(!(v[k]>0. && v[k]<=v[axes-1] && v[k]<.01)) return 6;
        double full=2.*std::asin(std::sqrt(v[axes-1]))/step;
        if(cy-full<=-1. || cy+full>=sub*ny || cx-full/std::cos(std::abs(dc)+full*step)<=-1.
           || cx+full/std::cos(std::abs(dc)+full*step)>=sub*nx) return 7;
        int lo=int(std::floor(cy-full))+1, hi=int(std::ceil(cy+full));
        for(int yy=lo;yy<hi;yy++){
            double dy=(yy-cy)*step;
            double t=std::sin(.5*dy);
            double u=t*t, cs=std::cos(dc+dy), fac=1./(cc*cs);
            const double *row=buffer.data()+stride*(yy/sub);
            for(int k=0;k<axes;k++) {
                if(u>=v[k]) continue;
                double sinra=(v[k]-u)*fac;
                if(!(sinra>=0. && sinra<1.)) return 8;
                double dx=2.*std::asin(std::sqrt(sinra))/step;
                int a=int(std::floor(cx-dx))+1, b=int(std::ceil(cx+dx));
                if(a<0||b>sub*nx) return 9;
                if(a<b) span(m+width*k,row,a,b,sub,cs);
            }
        }
        for(int k=0;k<axes*width;k++) m[k]*=step*step;
    }
    return 0;
}
