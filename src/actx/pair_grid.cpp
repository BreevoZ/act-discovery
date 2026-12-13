// Z31. Weighted survey counts through compensated radial kernels.
// Input rows are unit Cartesian direction, chi, catalog weight, list code.
// Anchors have unit Cartesian direction, chi, RA and Dec in degrees.
#include <cstdint>
#include <cmath>
#include <algorithm>

namespace {
constexpr double degree=0.0174532925199432957692;

inline int shell(double v){
    if (v<12.) return 0;
    if (v<24.) return 1;
    if (v<48.) return 2;
    if (v<72.) return 3;
    if (v>=84. && v<108.) return 4;
    return -1;
}

inline int interval(int row,int lo,int hi,const int32_t *ptr,int m,
                    const double *a,const double *points,double chi2,double hole,
                    const double *inv,const double *norm,double *out){
    const int start=ptr[row+lo],end=ptr[row+hi];
    if(start<0 || end<start || end>m) return 3;
    for(int j=start;j<end;j++){
        const double *b=points+6LL*j;
        int h=shell(std::abs(a[3]-b[3]));
        if(h<0) continue;
        double x=a[0]-b[0],y=a[1]-b[1],z=a[2]-b[2];
        double r2=chi2*(x*x+y*y+z*z);
        if(r2<hole || r2>=256.) continue;
        const int id=int(b[5]);
        if(id<0 || id>2 || id!=b[5] || b[4]<=0.) return 4;
        double *v=out+6*(5*id+h);
        for(int k=0;k<3;k++){
            if(r2>=(8+4*k)*(8+4*k)) continue;
            double u=(r2-hole)*inv[k],w=norm[k]*b[4];
            v[k]+=std::sqrt(5.)*(1.-6.*u*(1.-u))*w;
            v[3+k]+=w;
        }
    }
    return 0;
}
}

extern "C" int pair_grid(int n,int m,int scale,int layers,int threads,
        double base,double step,double inner,const double *anchors,const double *points,
        const int32_t *ptr,double *out){
    if(n<1 || m<1 || scale<1 || scale>8 || layers<1 || threads<1 || threads>8 ||
       !(step>0. && inner>0.)) return 1;
    const int nx=360*scale,ny=180*scale;
    if(1LL*nx*ny*layers>1500000000 || ptr[0]!=0 || ptr[1LL*nx*ny*layers]!=m) return 1;
    int err=0;
    #pragma omp parallel for num_threads(threads) schedule(static,64) reduction(max:err)
    for(int i=0;i<n;i++){
        const double *a=anchors+6LL*i;
        const double r=a[3],lon=a[4],lat=a[5],chi2=r*r,hole=inner*chi2;
        if(!(r>100. && hole<64. && lat>=-90. && lat<=90. && lon>=0. && lon<360.)){
            err=std::max(err,2);
            continue;
        }
        double inv[3],norm[3];
        for(int k=0;k<3;k++){
            inv[k]=1./((8+4*k)*(8+4*k)-hole);
            norm[k]=12.*std::sqrt(inv[k]);
        }
        const double radius=2.*std::asin(8./r)/degree+1.e-9;
        const int yl=std::max(0,int(std::floor((90.+lat-radius)*scale)));
        const int yh=std::min(ny-1,int(std::floor((90.+lat+radius)*scale)));
        const int zl=std::max(0,int(std::floor((r-base-108.-1.e-8)/step)));
        const int zh=std::min(layers-1,int(std::floor((r-base+108.+1.e-8)/step)));
        int xl=0,xh=nx;
        if(std::abs(lat)+radius<90.){
            double bound=std::asin(std::min(1.,std::sin(radius*degree)/std::cos(lat*degree)))/degree+1.e-9;
            xl=int(std::floor((lon-bound)*scale));
            xh=int(std::floor((lon+bound)*scale))+1;
            if(xl<0) {xl+=nx; xh+=nx;}
            if(xh-xl>=nx) {xl=0;xh=nx;}
        }
        if(xl<0 || xl>=nx || xh<=xl || xh>2*nx){
            err=std::max(err,5);
            continue;
        }
        for(int y=yl;y<=yh;y++) for(int z=zl;z<=zh;z++){
            const int row=(y*layers+z)*nx;
            int rc=interval(row,xl,std::min(xh,nx),ptr,m,a,points,chi2,hole,inv,norm,out+90LL*i);
            if(!rc && xh>nx) rc=interval(row,0,xh-nx,ptr,m,a,points,chi2,hole,inv,norm,out+90LL*i);
            err=std::max(err,rc);
        }
    }
    return err;
}
