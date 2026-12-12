// N. Native ACT CAR averages at fixed angular scale. All maps big-endian, f32.
#include "radial.hpp"
#include <cstdint>
#include <cstring>

static inline double val(const unsigned char *map,long i) {
    uint32_t u;
    std::memcpy(&u,map+4*i,4);
#if __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
    u=__builtin_bswap32(u);
#endif
    float f;
    std::memcpy(&f,&u,4);
    return f;
}

extern "C" int circular(int n,const double *geo,const unsigned char *first,const unsigned char *second,
                        const unsigned char *third,int ny,int nx,double dra,double ddec,
                        double *output,int workers) {
    if(n<1 || workers<1 || dra>=0 || ddec<=0) return 1;
    const double amin=std::acos(-1.)/10800., r=16.5*amin;
    const double v=std::sin(.5*r),lim=v*v;
    int failed=0;
    #pragma omp parallel for schedule(dynamic,8) num_threads(workers) reduction(+:failed)
    for(int h=0;h<n;++h) {
        const double *g=geo+h*3;
        const double x=g[0],y=g[1],d=g[2],cd=std::cos(d);
        const double dx=std::asin(std::sin(r)/cd)/std::abs(dra);
        const int i0=int(std::ceil(x-dx)),i1=int(std::floor(x+dx));
        const int j0=int(std::ceil(y-r/ddec)),j1=int(std::floor(y+r/ddec));
        if(j0<0 || j1>=ny || i1-i0>512 || j1-j0>512 || i1<i0 || j1<j0) {
            failed+=1;
            continue;
        }
        double lon[513],norm[9]={};
        for(int i=i0;i<=i1;++i) {
            const double u=std::sin(.5*(i-x)*dra);
            lon[i-i0]=u*u;
        }
        double *out=output+h*27;
        for(int j=j0;j<=j1;++j) {
            const double lat=(j-y)*ddec,sd=std::sin(.5*lat),ct=std::cos(d+lat);
            for(int i=i0;i<=i1;++i) {
                const double hav=sd*sd+cd*ct*lon[i-i0];
                if(hav>lim) continue;
                const double t=2*std::asin(std::sqrt(hav))/amin;
                const long idx=long(j)*nx+(i+nx)%nx;
                const double a=val(first,idx),b=val(second,idx),c=val(third,idx);
                auto add=[&](int k,double w) {
                    norm[k]+=w;
                    out[k*3]+=w*a;
                    out[k*3+1]+=w*b;
                    out[k*3+2]+=w*c;
                };
                const int ann=t<1.5?3:(t<3.?4:(t<5.?5:(t<8.?6:(t<12.?7:8))));
                add(ann,ct);
                const double q=std::exp(-t*t/18.);
                add(2,ct*q);
                if(t<=8.25) {
                    const double p=q*q*q*q;
                    add(1,ct*p);
                    if(t<=4.125) add(0,ct*p*p*p*p);
                }
            }
        }
        for(int k=0;k<9;++k) {
            if(!(norm[k]>0)) {failed+=1;continue;}
            for(int i=0;i<3;++i) out[k*3+i]/=norm[k];
        }
    }
    return failed;
}
