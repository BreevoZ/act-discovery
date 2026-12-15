// Native ACT CAR aperture on four map planes, with half-row mask bracketing.
#include <cmath>
#include <cstdint>
#include <cstring>

namespace {
// FITS pixels are big-endian IEEE binary32. Decode without aliasing or aligned loads.
inline double pixel(const uint8_t* map, int64_t j) {
    const uint8_t* p=map+4*j;
    const uint32_t v=(uint32_t(p[0])<<24)|(uint32_t(p[1])<<16)|(uint32_t(p[2])<<8)|p[3];
    float a;
    static_assert(sizeof(a)==sizeof(v));
    std::memcpy(&a,&v,sizeof(a));
    return a;
}

inline double value(double t,const double* c) {
    double one=0.,two=0.;
    for(int k=16;k>=1;--k) {
        double a=2.*t*one-two+c[k];
        two=one; one=a;
    }
    return t*one-two+c[0];
}
}

extern "C" int tail_window_pixels(int n,int ny,int nx,const double* pos,const double* coeff,
  const uint8_t* a,const uint8_t* b,const uint8_t* c,const uint8_t* d,
  const uint8_t* f,const uint8_t* s,const uint8_t* i,int threads,double* out) {
    if(n<1 || ny<68 || ny>10320 || nx<96 || nx>43200 || threads<1 || threads>6) return 1;
    const double step=std::acos(-1.)/21600.;
    const double sine=std::sin(15.*step);
    const double denom=sine*sine;
    int invalid=0;
    #pragma omp parallel for num_threads(threads) schedule(static) reduction(|:invalid)
    for(int k=0;k<n;k++) {
        const double* p=pos+3LL*k;
        const double x=p[0],y=p[1],lat=p[2];
        if(!(x>=0. && x<nx && y>=32. && y<=ny-34. && std::abs(lat)<.62)) {
            invalid=1; continue;
        }
        // The cosine latitude factor gives <38 columns at this latitude, 30 rows.
        constexpr int dx=40;
        int col[2*dx+1];
        double lon[2*dx+1];
        const double coslat=std::cos(lat);
        for(int j=0;j<2*dx+1;j++) {
            const int u=int(std::round(x))+j-dx;
            col[j]=(u+nx)%nx;
            const double h=std::sin((x-u)*.5*step);
            lon[j]=h*h*coslat;
        }
        double sums[2][5]={};
        double edge=0.;
        int npix=0,fail=0;
        const int mid=int(std::round(y));
        for(int v=mid-31;v<=mid+31;v++) {
            const double diff=(v-y)*step;
            const double h=std::sin(.5*diff);
            const double area=std::cos(lat+diff);
            for(int j=0;j<2*dx+1;j++) {
                const double t=(h*h+area*lon[j])/denom;
                if(t>1.) continue;
                const int64_t id=int64_t(v)*nx+col[j];
                const double w=value(1.-2.*t,coeff)*area;
                const int m=w<0.;
                double* r=sums[m];
                const double u=std::abs(w);
                r[0]+=u;
                r[1]+=u*pixel(a,id);
                r[2]+=u*pixel(b,id);
                r[3]+=u*pixel(c,id);
                r[4]+=u*pixel(d,id);
                npix++;
                // Match the precision of a vector comparison on the float32 footprint.
                if(!(pixel(f,id)>.99f && pixel(f,id+nx)>.99f)) invalid=1;
                if(s[id]!=128 || s[id+nx]!=128 || i[id]!=128 || i[id+nx]!=128) {
                    fail++;
                    edge+=u;
                }
            }
        }
        if(!(sums[0][0]>0. && sums[1][0]>0.)) {invalid=1;continue;}
        double* r=out+7LL*k;
        for(int m=0;m<4;m++) r[m]=sums[0][m+1]/sums[0][0]-sums[1][m+1]/sums[1][0];
        r[4]=npix;r[5]=fail;r[6]=edge/(sums[0][0]+sums[1][0]);
    }
    return invalid ? 2 : 0;
}
