// Z1. Integrate the actual CAR pixels through round sky apertures.
// Piecewise-constant intensities, analytic longitude integration and Gauss-Legendre latitude.
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <cstring>

static inline double pixel(const unsigned char* src,int64_t i){
    uint32_t u;
    std::memcpy(&u,src+4*i,4);
#if __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
    u=__builtin_bswap32(u);
#endif
    float x;
    std::memcpy(&x,&u,4);
    return x;
}

extern "C" int integrate(int n,int nr,int m,int ng,const double *geo,const double *rad,
     const double *nodes,const double *weights,const unsigned char *a,const unsigned char *b,
     const unsigned char *c,const unsigned char *d,int ny,int nx,double dra,double ddec,
     double *output,int workers){
    if(n<=0 || nr<1 || nr>16 || ng<1 || m<1 || m>4 || dra>=0. || ddec<=0. || workers<1) return 1;
    const unsigned char *images[4]={a,b,c,d};
    double hav[16]={},r=0.;
    for(int k=0;k<nr;k++){
        r=std::max(r,rad[k]);
        double s=std::sin(.5*rad[k]);
        hav[k]=s*s;
    }
    int failed=0;
    #pragma omp parallel for schedule(dynamic,64) num_threads(workers) reduction(+:failed)
    for(int h=0;h<n;h++){
        double x=geo[3*h],y=geo[3*h+1],dec=geo[3*h+2],cd=std::cos(dec);
        const double dx=std::asin(std::sin(r)/cd)/(-dra);
        int i0=int(std::floor(x-dx))-1,i1=int(std::ceil(x+dx))+1,w=i1-i0+1;
        int j0=int(std::floor(y-r/ddec)),j1=int(std::ceil(y+r/ddec));
        if(j0<0 || j1>=ny || w>255 || w<1 || w>=nx){
            failed++;
            continue;
        }
        double sum[257][4]={};
        double *out=output+int64_t(h)*nr*(m+1);
        const double center=x-i0+.5;
        for(int j=j0;j<=j1;j++){
            const double lower=(j-.5-y)*ddec,upper=lower+ddec;
            if(lower>=r || upper<=-r) continue;
            for(int q=0;q<w;q++){
                const int64_t index=int64_t(j)*nx+(i0+q+nx)%nx;
                for(int l=0;l<m;l++) sum[q+1][l]=sum[q][l]+pixel(images[l],index);
            }
            for(int k=0;k<nr;k++){
                double lo=std::max(lower,-rad[k]),hi=std::min(upper,rad[k]);
                if(lo>=hi) continue;
                double half=(hi-lo)*.5,mid=(hi+lo)*.5;
                double *v=out+k*(m+1);
                for(int g=0;g<ng;g++){
                    double off=mid+half*nodes[g],cs=std::cos(dec+off),s=std::sin(.5*off);
                    double span=2.*std::asin(std::sqrt(std::max(0.,(hav[k]-s*s)/(cd*cs))))/(-dra);
                    double u=center-span,t=center+span;
                    int il=int(u),ir=int(t);
                    if(u<0. || t>=w){ failed++; continue; }
                    double wt=cs*half*weights[g]*(-dra);
                    v[0]+=wt*(t-u);
                    for(int l=0;l<m;l++){
                        double left=sum[il][l]+(u-il)*(sum[il+1][l]-sum[il][l]);
                        double right=sum[ir][l]+(t-ir)*(sum[ir+1][l]-sum[ir][l]);
                        v[l+1]+=wt*(right-left);
                    }
                }
            }
        }
    }
    return failed;
}
