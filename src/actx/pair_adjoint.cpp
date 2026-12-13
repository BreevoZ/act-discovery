// Native CAR transpose of the pixel center aperture in radius_cells.cpp.
// Scatter row differences. The caller takes the prefix and applies the mask.
#include <algorithm>
#include <cmath>
#include <cstddef>

namespace {
constexpr int edges=16;
}

extern "C" int pair_adjoint(int n,int ny,int nx,int nc,double step,double dec0,
        const double *pos,const double *sin2,const double *coeff,double *out){
    if(n<=0||n>200000||ny<=0||nx<=0||ny>2048||nx>2048||nc<=0||nc>24||
       !(step>0. && step<.01 && std::abs(dec0)<1.3 && std::abs(dec0+ny*step)<1.3)) return 1;
    const std::size_t stride=(nx+1)*nc;
    for(int i=0;i<n;i++){
        double x=pos[2*i], y=pos[2*i+1];
        if(!(x>=0. && x<nx && y>=0. && y<ny)) return 2;
        double cx=(x+.5)-.5, cy=(y+.5)-.5;
        double dc=dec0+y*step, cc=std::cos(dc);
        const double *v=sin2+i*edges;
        const double *w=coeff+i*edges*nc;
        for(int k=0;k<edges;k++) if(!(v[k]>0. && v[k]<=v[edges-1] && v[k]<.01)) return 3;
        double full=2.*std::asin(std::sqrt(v[edges-1]))/step;
        double half=full/std::cos(std::abs(dc)+full*step);
        if(cy-full<=-1. || cy+full>=ny || cx-half<=-1. || cx+half>=nx) return 4;
        int lo=int(std::floor(cy-full))+1, hi=int(std::ceil(cy+full));
        for(int yy=lo;yy<hi;yy++){
            double dy=(yy-cy)*step;
            double t=std::sin(.5*dy);
            double u=t*t, cs=std::cos(dc+dy), fac=1./(cc*cs);
            double *row=out+stride*yy;
            for(int k=0;k<edges;k++){
                if(u>=v[k]) continue;
                double sinra=(v[k]-u)*fac;
                if(!(sinra>=0. && sinra<1.)) return 5;
                double dx=2.*std::asin(std::sqrt(sinra))/step;
                int a=int(std::floor(cx-dx))+1, b=int(std::ceil(cx+dx));
                if(a<0||b>nx) return 6;
                if(a>=b) continue;
                double *left=row+nc*a, *right=row+nc*b;
                for(int j=0;j<nc;j++){
                    double value=cs*w[k*nc+j];
                    left[j]+=value;
                    right[j]-=value;
                }
            }
        }
    }
    return 0;
}
