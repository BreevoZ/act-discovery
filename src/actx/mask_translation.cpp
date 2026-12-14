// Z39. CAR prefixes for concurrent translations of two binary sky exclusions.
// Mask row y+1/2 is at the latitude of science row y in mask coordinates.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <new>
#include <vector>

namespace {
constexpr int shifts=7;
constexpr int dim=2+shifts;
constexpr int outcols=dim+1+shifts;
constexpr int radii=16;
using Counts=std::array<uint16_t,dim>;
using Sums=std::array<double,dim+1>;

int caps(const Counts* a,int ny,int nx,int begin,int end,double x,double y,
         double dec,double step,double radius,double *result) {
    // Native mask centers within a closed spherical cap. Both RA limits inclusive.
    const double limit=std::sin(.5*radius)*std::sin(.5*radius);
    double dy=radius/step;
    if(y-dy<0. || y+dy>ny-1.) return 8;
    int lo=int(std::floor(y-dy)),hi=int(std::ceil(y+dy));
    int total=0;
    for(int j=lo;j<=hi;j++){
        double lat=(j-y)*step;
        double d=std::sin(.5*lat);
        double remain=limit-d*d;
        if(remain<0. || std::abs(lat)>radius) continue;
        double dx=2.*std::asin(std::sqrt(remain/(std::cos(dec)*std::cos(dec+lat))))/step;
        if(!std::isfinite(dx)) return 8;
        int left=int(std::ceil(x-dx)),right=int(std::floor(x+dx))+1;
        if(left<0 || right>nx) return 8;
        if(left>=right) continue;
        const Counts *row=a+(nx+1)*j;
        for(int k=begin;k<end;k++) {
            if(row[right][k]-row[left][k]!=right-left) result[k]=0.;
        }
        total+=right-left;
    }
    return total>0 ? 0 : 9;
}
}

// raw is (ny+1,nx,9) with footprint at zero, footprint at every offset,
// then one good-source indicator for each translated pair of masks.
// The input must include all pixels in the maximum disk plus a margin.
extern "C" int mask_translation(int n,int ny,int nx,double step,double d0,
         double footprint,double hole,const double *pos,const double *edges,
         const uint8_t *raw,double *out) {
    if(n<1 || n>200000 || nx<1 || ny<1 || nx>2048 || ny>2048 ||
       !(step>0. && step<.001 && std::abs(d0)<1. &&
         std::abs(d0+ny*step)<1. && footprint>=hole && hole>=step && footprint<.02)) return 1;
    std::vector<Counts> mask,sky;
    try {
        mask.resize((ny+1)*(nx+1));
        sky.resize(ny*(nx+1));
    } catch(const std::bad_alloc&) {return 2;}
    for(int j=0;j<=ny;j++){
        Counts *m=mask.data()+(nx+1)*j;
        for(int i=0;i<nx;i++){
            const uint8_t *a=raw+(j*nx+i)*dim;
            for(int k=0;k<dim;k++){
                if(a[k]>1) return 3;
                m[i+1][k]=m[i][k]+a[k];
            }
            if(a[1]>a[0]) return 3;
            if(j==ny) continue;
            Counts *s=sky.data()+(nx+1)*j;
            const uint8_t *b=a+nx*dim;
            for(int k=1;k<dim;k++) s[i+1][k]=s[i][k]+(a[k]&b[k]);
            s[i+1][0]=s[i][0]+(a[0]&b[0]&a[2]&b[2]);
        }
    }
    for(int j=0;j<n;j++){
        double x=pos[2*j],y=pos[2*j+1],dec=d0+step*y,cc=std::cos(dec);
        if(!(x>=0. && y>=0. && x<nx && y<ny)) return 4;
        const double *e=edges+radii*j;
        for(int i=0;i<radii;i++)
            if(!(e[i]>0. && e[i]<=e[radii-1] && e[i]<.01)) return 5;
        double *v=out+outcols*j;
        std::fill(v,v+outcols,1.);
        int rc=caps(mask.data(),ny+1,nx,0,1,x,y+.5,dec,step,footprint,v);
        if(rc) return rc;
        rc=caps(mask.data(),ny+1,nx,2,dim,x,y+.5,dec,step,hole,v);
        if(rc) return rc;
        const double r=2.*std::asin(std::sqrt(e[radii-1]))/step;
        const int lo=int(std::floor(y-r))+1,hi=int(std::ceil(y+r));
        if(lo<0 || hi>ny) return 6;
        std::array<Sums,radii> sum{};
        for(int row=lo;row<hi;row++){
            const Counts *prefix=sky.data()+(nx+1)*row;
            const double lat=(row-y)*step;
            const double ss=std::sin(.5*lat),u=ss*ss;
            const double cs=std::cos(dec+lat),inv=1./(cc*cs);
            for(int k=0;k<radii;k++){
                if(u>=e[k]) continue;
                double dx=2.*std::asin(std::sqrt((e[k]-u)*inv))/step;
                if(!std::isfinite(dx)) return 6;
                int left=int(std::floor(x-dx))+1,right=int(std::ceil(x+dx));
                if(left<0 || right>nx) return 6;
                if(left>=right) continue;
                const Counts &a=prefix[left],&b=prefix[right];
                if(k==radii-1 && b[1]-a[1]!=right-left) v[1]=0.;
                auto &s=sum[k];
                s[0]+=cs*(right-left);
                for(int l=0;l<dim;l++) s[l+1]+=cs*(b[l]-a[l]);
            }
        }
        for(auto &s:sum) for(auto &a:s) a*=step*step;
        for(int k=1;k<radii;k++){
            int h=(k%5==1) ? 0 : k-1;
            double full=sum[k][0]-sum[h][0];
            if(!(full>0.)) return 7;
            v[dim]=std::min(v[dim],(sum[k][1]-sum[h][1])/full);
            for(int l=0;l<shifts;l++){
                double f=(sum[k][l+3]-sum[h][l+3])/full;
                v[dim+1+l]=std::min(v[dim+1+l],f);
            }
        }
    }
    return 0;
}
